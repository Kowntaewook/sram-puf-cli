"""Bounded residual correction on XMC and a prespecified fixed-prefix external mean."""
from math import sqrt
from statistics import fmean, stdev

import center48
import rank48_guard as baseline
from rank48_method import PREFIX, PANELS, models, guard, clip
from portable48_method import summarize

OUT = baseline.rank.OUT.parent/'residual48'
METHODS = ('protected','residual')

# Feature position, development mean, standard deviation, weight in thousandths of a pp.
# Both historical XMC panels informed this layer. It is common to all source refits.
TERMS = (
    (0, 0, 1, -4.43),
    (12, 0.023643460142019575, 0.001809236913047457, -8.06),
    (6, 0.6425968324937598, 0.5304285580542102, 2.87),
    (61, 0.4006817066231012, 0.2756373354464685, 13.2),
    (22, 0.012999954612731334, 0.11276235545291588, 0.31),
    (74, 0.03823428296387449, 0.07454127832204306, -4.15),
    (63, -0.0037341641448518344, 0.04466623886049911, -1.78),
    (64, 0.3227117773585649, 0.10227731998565952, 9.17),
    (65, 0.38006786370650963, 0.05578435618234214, -9.47),
    (77, 0.30000243038019075, 0.07497003429965841, -5.7),
    (78, 0.11447651374859708, 0.05142918650726243, 12.57),
    (83, 0.014060697250280585, 0.016172871649021033, 1.57),
    (26, -2.6362744038937302, 0.22758686259221247, 3.66),
    (4, 0.13073022619943597, 0.22322469431075367, -3.85),
    (5, 1.2325622901881457, 0.49439463812441786, 0.23),
    (7, 0.5954547702171167, 0.22096736255952729, 1.62),
    (8, 0.038266646752650534, 0.3028066086126678, -1.93),
    (14, -0.12830629263396398, 0.08133506171507178, 11.99),
    (16, -0.009179076405033303, 0.21838902787009043, 0.06),
    (23, 0.4452711348984826, 0.23139817669287296, -7.59),
    (24, -0.47829827193006014, 0.26842157829896107, -1.82),
    (25, 0.2839296301842676, 0.16181630702101907, -6.33),
    (27, 0.3178992473913323, 0.1775086408294922, -6.27),
    (29, 0.0837729242735075, 0.04433241322281942, 2.96),
    (30, 0.10121837233696047, 0.0522734358896105, 5.2),
    (31, 0.12177491051081193, 0.04726180879956173, 3.1),
    (62, 2.437346418818064, 0.6669115408290645, 0.7),
    (66, 0.15549447495791244, 0.05955361783585099, 12.32),
    (67, 0.12199555888748595, 0.055519536186744614, -10.94),
    (68, 0.10479241389590349, 0.05164221763513158, -15.9),
    (69, 0.08577014011644221, 0.04686496882975446, 8.61),
    (70, 0.0627861858164983, 0.03990918352065057, 7.46),
    (71, 0.03950264607884398, 0.030129946176847992, 5.53),
    (72, -0.2644781798713917, 0.18067066259484135, 0.32),
    (73, -0.1498529840974387, 0.11440911751407727, -2.48),
    (75, 0.21014527666622268, 0.14990682482752188, -6.4),
    (76, 0.2908232355034136, 0.1735792384043719, -3.67),
    (79, 0.08374115091891132, 0.04518469005084574, -12.81),
    (80, 0.06590943725448935, 0.04007154444715293, 3.96),
    (81, 0.045671417999438836, 0.032430814463023726, 5.41),
    (82, 0.029104481271043765, 0.025187426441826314, -0.5),
    (84, -0.000810003177467312, 0.0042096556871516555, -2.17),
    (85, 0.08367213639333307, 0.005085794661169719, -10.19),
    (86, -0.00552178001555544, 0.011177781277680252, -0.81),
    (87, 0.1424737237884387, 0.012678658482476998, 12.66),
    (88, -0.019031863227447328, 0.023609029372425993, -1.27),
    (89, 0.2154188337816129, 0.025898774488745537, -5.83),
    (90, -0.024979495610142777, 0.04496400100658964, 7.02),
    (91, 0.2893785286342497, 0.046783637392685457, -4.44),
    (92, -0.007344762263091318, 0.0848014182477821, -7.81),
    (93, 0.3815900368090093, 0.08473234369735261, 4.77),
    (94, 0.03773330393504041, 0.149474282938604, -3.76),
    (95, 0.502456272401239, 0.14811488130863265, 4.46),
)


def correction(x,half):
    value = sum(w*clip((x[i]-loc)/sd,-3.,3.) for i,loc,sd,w in TERMS)/1000
    return clip(value,-.25*half,.25*half)


def external_radius(sd,n,total):
    """Finite population SE with a conservative working multiplier, no XMC coefficients."""
    return 2.58*sd*sqrt(1/n-1/total)


def calculate(data,total,target,stop,source=None,omit='none',scope='xmc'):
    if scope=='external':
        if source is not None or omit!='none':
            raise ValueError('The external mean does not use a training source or omission.')
        result = center48.calculate(data,total,target,stop)
        y = [fmean(r['pairs_pct']) for r in data['prefix']]
        center = fmean(y)
        half = external_radius(stdev(y),len(y),total)
        if half<=0:
            raise ValueError('No measurable between-board variation.')
        result.update(summarize(center,center-half,center+half),method='external_mean',training='none')
        return result
    if scope!='xmc':
        raise ValueError('Choose xmc or external before measurement.')
    result = baseline.calculate(data,total,target,stop,source,omit)
    center = result['verification_pct']
    _,x = guard.features(data['prefix'],stop,target)
    half = baseline.rank.radius(x,PREFIX[target])
    shift = 0. if result['fallback'] else correction(x,half)
    center += shift
    result.update(summarize(center,center-half,center+half),method='residual',
                  adjustment_pp=shift,adjustment_training='none' if result['fallback'] else 'both_panels')
    return result
