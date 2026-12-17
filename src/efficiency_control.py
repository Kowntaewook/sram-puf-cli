"""Post-selection comparator. Use all 48 already acquired boards in an uncorrected mean."""
import math
import random

import boot
import correction
import efficiency_plan as plan
import efficiency_study as study
import taltech


def controls():
    study.verify()
    out = []
    for chip in plan.CHIPS:
        values = (correction.calendar_panel() if chip=='STM32'
                  else boot.load_scores(chip)['no_first'])
        truth = correction.nine_mean(values)
        schedule = plan.PLANS['balanced_48x3']
        invoice = plan.bill(chip,'base',*plan.fixed_use(chip,schedule))[0]
        for sample,(seed,trials) in study.TESTS.items():
            rng = random.Random(seed)
            errors = []
            for _ in range(trials):
                boards,slots = boot.draw(rng,len(values))
                errors.append(math.fsum(values[b][j] for b,j in zip(boards,slots))/48-truth)
            for t in study.TARGETS:
                out.append(dict(sample=sample,seed=seed,trials=trials,panel=chip,target=t,
                                plan=schedule.name,cost_krw=invoice,
                                rmse=math.sqrt(math.fsum(v*v for v in errors)/trials),
                                exceed=100*sum(abs(v)>t for v in errors)/trials))
    return out


if __name__=='__main__':
    (plan.OUT/'all48.csv').write_bytes(taltech.csv_bytes(controls()))
