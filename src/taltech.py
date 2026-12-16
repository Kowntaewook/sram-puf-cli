"""TalTech external validation using the frozen nine-position estimator."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'taltech'
OUT = ROOT / 'results'
LOCK = ROOT / 'validation' / 'taltech.lock.json'
PROTOCOL = ROOT / 'validation' / 'TALTECH_PROTOCOL.md'
FREEZE = '2c332e1c46d96bb6ea2b6c25814209f13c189cd9'
LOCK_SHA = '4bafe61fec47ce6df9e08ca3a886bce7d4d3c215bfa1a3afcd90d68d028b7925'
PLAN_SHA = 'c4ce73e854de1fd2b9d1049948f634d98adc9382de75dae58e988270357fb5a4'


def check_hash(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f'고정한 파일의 SHA-256이 다릅니다. {path.name}')


def verify():
    check_hash(LOCK, LOCK_SHA)
    check_hash(PROTOCOL, PLAN_SHA)
    lock = json.loads(LOCK.read_text(encoding='utf8'))
    for path, sha in lock['sha256'].items():
        check_hash(ROOT/path, sha)
    return lock


def csv_bytes(rows):
    f = io.StringIO(newline='')
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return f.getvalue().encode('utf8')


def read_csv(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def dimensions(macro):
    return tuple(map(int, macro.split('_')[1].split('x')))


def parse(buf, depth, width):
    """Only structural checks here. Reject the record if any frame fails."""
    lines = [line for line in buf.split(b'\n') if line not in (b'', b'\r')]
    errors = Counter()
    if len(lines) != depth:
        errors['depth'] += 1
    words = []
    for line in lines:
        frame = line.removesuffix(b'\r')
        if len(frame) != 70:
            errors['length'] += 1
        elif frame.strip(b'01'):
            errors['binary'] += 1
        elif frame[3+width:67] != b'0'*(64-width):
            errors['padding'] += 1
        else:
            words.append(frame[3:3+width])
    return (None if errors else int(b''.join(words), 2)), errors


def blob(reader, oid):
    reader.stdin.write(oid.encode('ascii') + b'\n')
    reader.stdin.flush()
    head = reader.stdout.readline().split()
    if len(head) != 3 or head[1] != b'blob' or head[0].decode() != oid:
        raise ValueError('원본 Git 객체를 확인할 수 없습니다.')
    data = reader.stdout.read(int(head[2]))
    obj = b'blob ' + head[2] + b'\0' + data
    if reader.stdout.read(1) != b'\n' or hashlib.sha1(obj).hexdigest() != oid:
        raise ValueError('Git blob 검산에 실패했습니다.')
    return data


def inspect_source(repo, lock):
    git = ['git', '--no-replace-objects', '-C', str(repo)]
    commit = lock['source_commit']
    listing = subprocess.check_output([*git, 'ls-tree', '-r', commit], text=True)
    entries = {}
    for row in listing.splitlines():
        info, path = row.split('\t', 1)
        if path in entries:
            raise ValueError('Git 경로가 중복되었습니다.')
        entries[path] = info.split()[-1]
    macros, audit, issues = {}, [], []
    with subprocess.Popen([*git, 'cat-file', '--batch'], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE) as reader:
        for macro in lock['macros']:
            depth, width = dimensions(macro)
            digest = hashlib.sha256()
            chips = []
            totals = Counter()
            for chip in lock['chips']:
                readings = []
                for cycle in lock['cycles']:
                    path = f'chip{chip}/out{cycle}/TOP_PUF_{macro}_out{cycle}.txt'
                    oid = entries.get(path)
                    if oid is None:
                        value, errors = None, Counter(missing=1)
                    else:
                        digest.update(f'{path} {oid}\n'.encode())
                        value, errors = parse(blob(reader, oid), depth, width)
                    if errors:
                        totals['bad_files'] += 1
                        totals.update(errors)
                        for reason, n in errors.items():
                            issues.append(dict(macro=macro, chip=chip, cycle=cycle,
                                               reason=reason, count=n, blob=oid))
                    readings.append(value)
                chips.append(readings)
            if not totals:
                macros[macro] = chips
            audit.append(dict(macro=macro, bits=depth*width, included=not totals,
                              expected=len(chips)*len(lock['cycles']),
                              **{k:totals[k] for k in ('bad_files','missing','depth','length','binary','padding')},
                              paths_and_oids_sha256=digest.hexdigest()))
        reader.stdin.close()
        if reader.wait():
            raise ValueError('원본을 읽지 못했습니다.')
    return macros, audit, issues


def prepare(repo, lock):
    import boot
    # Complete the structural checks on every macro before computing any score.
    macros, audit, issues = inspect_source(repo, lock)
    rows = []
    for name, chips in macros.items():
        for chip, x in zip(lock['chips'], chips):
            counts = {f'c{i+2}_{j+2}': (x[i]^x[j]).bit_count() for i,j in boot.PAIRS}
            rows.append(dict(macro=name, chip=chip, **counts))
    DATA.mkdir(exist_ok=True, parents=True)
    files = {'audit.csv':csv_bytes(audit), 'issues.csv':csv_bytes(issues) if issues else b'macro,chip,cycle,reason,count,blob\n',
             'pairs.csv':csv_bytes(rows) if rows else b'macro,chip\n'}
    for name, data in files.items():
        (DATA/name).write_bytes(data)
    metadata = dict(freeze=FREEZE, source=lock['source_commit'],
                    sha256={k:hashlib.sha256(v).hexdigest() for k,v in files.items()})
    (DATA/'manifest.json').write_text(json.dumps(metadata, indent=2)+'\n', encoding='utf8')


def load_panels(lock):
    import boot
    import correction
    manifest = json.loads((DATA/'manifest.json').read_text(encoding='utf8'))
    if manifest['freeze'] != FREEZE or manifest['source'] != lock['source_commit']:
        raise ValueError('측정 자료 버전이 다릅니다.')
    for key in ('pairs.csv','issues.csv','audit.csv'):
        check_hash(DATA/key, manifest['sha256'][key])
    audit = read_csv(DATA/'audit.csv')
    if [r['macro'] for r in audit] != lock['macros']:
        raise ValueError('검증 대상 목록이 다릅니다.')
    groups = {r['macro']:[] for r in audit if r['included']=='True'}
    for r in read_csv(DATA/'pairs.csv'):
        groups[r['macro']].append(r)
    for name, rows in groups.items():
        if [int(r['chip']) for r in rows] != lock['chips']:
            raise ValueError('칩 순서 또는 개수가 다릅니다.')
        bits = math.prod(dimensions(name))
        panel, means = [], []
        for r in rows:
            x = [int(r[f'c{i+2}_{j+2}']) for i,j in boot.PAIRS]
            if not 0 <= min(x) <= max(x) <= bits:
                raise ValueError('회차별 불일치 개수가 잘못되었습니다.')
            means.append(100*sum(x)/(36*bits))
            panel.append([100*(x[a]+x[b]+x[c])/(3*bits) for a,b,c in boot.TRIPLE_PAIRS])
        truth = math.fsum(means)/len(rows)
        if not math.isclose(correction.nine_mean(panel), truth, rel_tol=0, abs_tol=1e-12):
            raise ValueError('전체 기준값과 세 회차 조합 평균이 일치하지 않습니다.')
        yield name, panel, truth


def run(lock):
    import boot
    import correction
    if tuple(lock['checkpoints']) != boot.CHECKS:
        raise ValueError('종료 시점이 변경되었습니다.')
    summary, details = [], []
    for name, panel, truth in load_panels(lock):
        for t in lock['targets']:
            role = ('primary' if name == lock['primary_macro'] else 'secondary') if t == lock['primary_target'] else 'sensitivity'
            model = correction.model_for(lock['reference'], t)
            metrics, groups = correction.evaluate(panel, truth, model, t, lock['trials'], lock['seed'])
            counts = {f"n{g['value']}":g['trials'] for g in groups if g['group']=='boards'}
            summary.append(dict(macro=name, role=role, chips=len(panel), reference=lock['reference'],
                                truth_pct=truth, **{f'n{n}':counts.get(f'n{n}',0) for n in boot.CHECKS}, **metrics))
            details.extend(dict(macro=name, target_rmse_pp=t, **g) for g in groups)
        print(f'{name} 검산 완료', file=sys.stderr, flush=True)
    if not summary:
        raise ValueError('평가 가능한 구성이 없습니다.')
    verify()
    (OUT/'taltech.csv').write_bytes(csv_bytes(summary))
    (OUT/'taltech_conditions.csv').write_bytes(csv_bytes(details))


def main():
    p = argparse.ArgumentParser(description='고정한 XMC 모델로 TalTech 외부 검증을 재현합니다.')
    p.add_argument('--download', action='store_true', help='고정한 원본을 Git으로 받고 집계합니다.')
    p.add_argument('--prepare', action='store_true', help='로컬 원본에서 구조 검사와 집계를 수행합니다.')
    p.add_argument('--repo', type=Path, default=ROOT/'raw'/'taltech.git', help='원본 Git 경로')
    p.add_argument('--run', action='store_true', help='집계 자료에서 고정한 모든 실험을 다시 실행합니다.')
    p.add_argument('--all', action='store_true', help='민감도 분석을 포함합니다.')
    p.add_argument('--format', choices=['table','csv'], default='table')
    args = p.parse_args()
    lock = verify()
    if args.download:
        if not args.repo.exists():
            args.repo.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(['git','init','--bare','-q',str(args.repo)], check=True)
        subprocess.run(['git','-C',str(args.repo),'-c','credential.helper=','fetch','--depth=1','--no-tags',
                        'https://github.com/'+lock['source']+'.git',lock['source_commit']],check=True)
    if args.prepare or args.download:
        prepare(args.repo, lock)
        if not args.run:
            print('입력 검사를 마쳤습니다. 재계산은 --run으로 실행하세요.')
            return
    if args.run:
        run(lock)
    rows = read_csv(OUT/'taltech.csv')
    if not args.all:
        rows = [r for r in rows if r['role'] != 'sensitivity']
    if args.format == 'csv':
        sys.stdout.write(csv_bytes(rows).decode('utf8'))
        return
    print('TalTech · 50칩 · 2~10회 · 조건별 50,000회 · RMSE 단위 %p')
    print('구성                    목표     무보정    대수별    항상 선형   자동 선택    적용 수')
    for r in rows:
        vals = '   '.join(f"{float(r[k+'_rmse_pp']):8.4f}" for k in ('raw','by_stop','linear','auto'))
        print(f"{r['macro']:22} {r['target_rmse_pp']} {vals}   {r['apply_count']}")
    for r in rows:
        if r['role'] == 'primary':
            print(f"주 분석 · P6 · 무보정 MSE − 자동 선택 MSE {float(r['gain_mse_pp2']):+.6f} (%p)²"
                  f" · 조건부 MCSE {float(r['conditional_mcse_pp2']):.6f} (%p)²")
            print(f"절대오차 {r['target_rmse_pp']}%p 초과율 · 무보정 {float(r['raw_exceed_pct']):.2f}%"
                  f" · 자동 선택 {float(r['auto_exceed_pct']):.2f}%")
            print('종료 시점별 횟수 · ' + ' · '.join(f"{n}칩 {int(r[f'n{n}']):,}회" for n in lock['checkpoints']))
    excluded = [r['macro'] for r in read_csv(DATA/'audit.csv') if r['included']=='False']
    print('입력 검사에서 제외한 구성', ', '.join(excluded) or '없음')
    if lock['primary_macro'] in excluded:
        print('주 분석 미산출')


if __name__ == '__main__':
    main()
