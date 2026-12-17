"""Exploratory protocol choices after the original transfer test. No fitted inputs."""
import random

import budget48_method as fixed
import conditional48_method as conditional
import portable48_method as base

BITS = {'prefix24':(24,25),'prefix30':(30,32),'prefix36':(36,32),'prefix48':(48,48)}
SUBSETS = {'six':6,'five':5}
SMALL = {'sample2':2,'sample3':3,'sample4':4,'sample6':6}
PER_PAIR = 128


def route(total,calendar=False):
    if type(total)!=int or total<2:
        raise ValueError('A known finite frame is required.')
    if calendar:
        if total!=84:
            raise ValueError('The existing paid calendar protocol requires a frame of 84.')
        return 'impute'
    if total<48:
        base.check_panel(total,4)
        return 'sample4'
    return 'six' if 48/total>=.5 else 'prefix36'


def plan(name,total,seed,addresses=None):
    rng = random.Random(seed)
    if name in SMALL:
        if type(addresses)!=int or addresses<1:
            raise ValueError('Provide the number of bit addresses.')
        rng.seed(f'bits-{seed}')
        for item in base.schedule(total,SMALL[name],seed):
            # Disjoint RNG stream for bit indices, including repeated requests of one pair.
            yield dict(**item,bit_indices=[rng.randrange(addresses) for _ in range(PER_PAIR)])
    elif name in SUBSETS and total>=48:
        for slot in range(1,25):
            yield dict(board_slot=slot,positions=sorted(rng.sample(range(1,10),SUBSETS[name])))
    elif name in BITS and total>=48:
        if type(addresses)!=int or addresses<1:
            raise ValueError('Provide the number of bit addresses.')
        n,m = BITS[name]
        pairs = list(base.combinations(range(1,10),2))
        for slot in range(1,n+1):
            for request in range(1,m+1):
                a,b = rng.choice(pairs)
                yield dict(board_slot=slot,request=request,position_a=a,position_b=b,
                           bit_index=rng.randrange(addresses))
    else:
        raise ValueError('Use a matching frame and method. The calendar reuses an existing assignment.')


def estimate(name,total,data):
    if name in SMALL:
        if (not isinstance(data,list) or len(data)!=total or any(not isinstance(r,list)
                or len(r)!=SMALL[name] or any(type(x)!=int or not 0<=x<=PER_PAIR for x in r)
                for r in data)):
            raise ValueError('Expected a matrix of per-pair mismatch counts from 0 to 128.')
        return base.stratified([[100*x/PER_PAIR for x in r] for r in data],total,SMALL[name])
    if name in SUBSETS and total>=48:
        if not isinstance(data,list) or len(data)!=24:
            raise ValueError('Expected exactly 24 rows of pair percentages.')
        result = fixed.estimate(data,SUBSETS[name],total,'t')
        return base.summarize(result['estimate_pct'],result['lower_pct'],result['upper_pct'])
    if name in BITS and total>=48:
        n,m = BITS[name]
        if (not isinstance(data,list) or len(data)!=n or any(type(x)!=int or not 0<=x<=m for x in data)
                or min(data)==max(data)):
            raise ValueError('Expected nonconstant, valid per-board mismatch counts.')
        return base.count_interval(data,total,n,m)
    if name=='impute' and total==84:
        keys = ('prefix','order','remaining','early_pairs')
        if (not isinstance(data,dict) or set(data)!=set(keys)
                or any(not isinstance(data[k],list) for k in keys)
                or any(type(x) not in (int,float) or not 0<=x<=100
                       for k in keys if k!='order' for x in data[k])):
            raise ValueError('Expected prefix, order, remaining and early_pairs arrays.')
        return base.summarize(*conditional.calendar(**data))
    raise ValueError('Unsupported method or frame.')
