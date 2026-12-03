# 
# statisticalPhysics.py                                                               
# 
# D. Clarke
# 
# A collection of methods relevant for statistical physics calculations. This includes
# tables for critical exponents and temperatures from the literature. Critical exponents
# are universal, so they are attached to UniversalityClass objects. Critical temperatures
# depend on the details of the lattice model, so they are attached to SpinModel objects.
# These tables are not exhaustive. We assume that estimates for multiple critical parameters coming from 
# the same paper have correctly accounted for correlations; i.e. we do not here account 
# for the fact that e.g. nu and eta coming from the same Markov chain are correlated.  
# We do however take into account correlations between exponents given in a paper and 
# exponents derived from that paper in this code using hyperscaling laws. This is done 
# in the background through gvar.
#


import numpy as np
import gvar as gv
import latqcdtools.base.logger as logger
from latqcdtools.base.check import checkType, checkDomain
from latqcdtools.statistics.statistics import gaudif 


def _printExponent(prefix, exponent):
    if exponent is not None:
        logger.info(prefix, exponent)


def _getParameter(parameterInfo):
    """
    Give the weighted average of literature values of some parameter. If there is
    only one known value, give that back.

    We follow the PDG prescription for averaging measurements x_i +/- s_i, see Section 5.2.2
    of the introduction to the Review of Particle Physics, DOI: 10.1103/PhysRevD.110.030001.
    With weights w_i = 1/s_i^2, the average and its error are
        xbar = sum_i w_i x_i / sum_i w_i,    s = (sum_i w_i)^(-1/2).
    If the x_i disagree, s underestimates the uncertainty. Therefore compute
        chi^2 = sum_i w_i (x_i - xbar)^2,    S = sqrt( chi^2/(N-1) ),
    and if S > 1, scale s up to S*s. The PDG computes S using only the x_i with s_i < 3 sqrt(N) s;
    we use all of them. The weights are plain numbers, so xbar is a linear combination of the
    gvars x_i, and gvar still propagates errors into exponents derived from xbar.
    """
    if len(parameterInfo)==1:
        for key in parameterInfo:
            return parameterInfo[key]
    else:
        _params = []
        for key in parameterInfo:
            _params.append(parameterInfo[key])
        _params = np.array(_params)
        w    = 1/gv.sdev(_params)**2
        xbar = np.sum(w*_params)/np.sum(w)
        chi2 = np.sum(w*(gv.mean(_params) - xbar.mean)**2)
        S    = np.sqrt(chi2/(len(_params)-1))
        if S > 1:
            # Stretch xbar about its mean, so that its error grows by S but it stays a linear
            # combination of the x_i.
            xbar = xbar.mean + S*(xbar - xbar.mean)
        return xbar


def _statisticalConsistencyCheck(parameterInfo,obs):
    for key1 in parameterInfo:
        for key2 in parameterInfo:
            m1 = gv.mean(parameterInfo[key1])
            e1 = gv.sdev(parameterInfo[key1])
            m2 = gv.mean(parameterInfo[key2])
            e2 = gv.sdev(parameterInfo[key2])
            q  = gaudif(m1,e1,m2,e2)
            if q<0.01:
                logger.warn(f"Statistical tension for {obs} between",key1,key2,round(q,2))


def _compareWithZero(err,tol) -> bool:
    """
    Check that err is consistent with zero. If err has an error bar, require that the probability of
    getting a deviation at least this large by chance is above 0.01, as in _statisticalConsistencyCheck.
    Otherwise require |err| < tol.
    """
    m = gv.mean(err)
    e = gv.sdev(err)
    if e < tol:
        return np.abs(m) < tol
    else:
        return gaudif(m,e,0,0) > 0.01



class UniversalityClass:

    """ 
    Skeleton universality class from which all others inherit.
    """

    symm  = None
    d     = None

    alphas = {} 
    betas  = {} 
    gammas = {} 
    deltas = {} 
    nus    = {} 
    etas   = {} 
    omegas = {} 

    alpha = None
    beta  = None
    gamma = None
    delta = None
    nu    = None
    eta   = None
    omega = None

    def __repr__(self) -> str:
        return "UniversalityClass"

    def name(self) -> str:
        return str(self.d)+"d, "+str(self.symm)

    def exponentSummary(self):
        logger.info()
        logger.info("Summary of "+self.name()+" critical exponents:")
        _printExponent(" alpha =",self.alpha)
        _printExponent("  beta =",self.beta)
        _printExponent(" gamma =",self.gamma)
        _printExponent(" delta =",self.delta)
        _printExponent(" omega =",self.omega)
        _printExponent("    nu =",self.nu)
        _printExponent("   eta =",self.eta)
        logger.info()

    def hyperscalingCheck(self, tol=1e-12) -> bool:
        lpass = True
        err1 = 2*self.beta+self.gamma-2+self.alpha
        err2 = 2*self.beta*self.delta-self.gamma-2+self.alpha
        err3 = self.nu*self.d-2+self.alpha
        err4 = self.gamma-self.nu*(2-self.eta)
        lpass *= _compareWithZero(err1,tol) 
        lpass *= _compareWithZero(err2,tol) 
        lpass *= _compareWithZero(err3,tol) 
        lpass *= _compareWithZero(err4,tol) 
        if not lpass:
            logger.TBFail(f"{self.name()} fails at least one hyperscaling relation")
            logger.TBFail(f"err1 = {err1}, err2 = {err2}, err3 = {err3}, err4 = {err4}")
        return lpass 


# 3d XY model
class O2_3d(UniversalityClass):
    symm = "O(2)"
    d    = 3
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    etas = {
        '10.1007/JHEP08(2016)036'     : gv.gvar('0.03852(64)'),
        '10.1103/PhysRevB.100.224517' : gv.gvar('0.03810(8)'),
    }
    nus  = {
        '10.1007/JHEP08(2016)036'     : gv.gvar('0.6719(11)'),
        '10.1103/PhysRevB.100.224517' : gv.gvar('0.67169(7)'),
    }

    eta   = _getParameter(etas)
    nu    = _getParameter(nus)
    gamma = nu*(2-eta)
    alpha = 2 - nu*d
    beta  = 0.5*(2-alpha-gamma)
    delta = (2-alpha+gamma)/(2*beta) 


# 3d Heisenberg model
class O3_3d(UniversalityClass):
    symm = "O(3)"
    d    = 3
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    etas = {
        '10.1007/JHEP08(2016)036'  : gv.gvar('0.0386(12)'),
    }
    nus  = {
        '10.1007/JHEP08(2016)036'  : gv.gvar('0.7121(28)'),
    }

    eta   = _getParameter(etas)
    nu    = _getParameter(nus)
    gamma = nu*(2-eta)
    alpha = 2 - nu*d
    beta  = 0.5*(2-alpha-gamma)
    delta = (2-alpha+gamma)/(2*beta) 


class O4_3d(UniversalityClass):
    symm = "O(4)"
    d    = 3
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    nus    = {
        '10.1103/PhysRevD.51.2404'         : gv.gvar('0.7479(90)')
    }
    betas  = {
        '10.1103/PhysRevD.51.2404'         : gv.gvar('0.3836(46)'),
        '10.1016/j.nuclphysb.2003.09.060'  : gv.gvar('0.380(2)'),
    }
    gammas = {
        '10.1103/PhysRevD.51.2404'         : gv.gvar('1.477(18)')
    }
    deltas = {
        '10.1016/j.nuclphysb.2003.09.060'  : gv.gvar('4.824(9)'),
    }

    beta  = _getParameter(betas) 
    delta = _getParameter(deltas) 
    gamma = _getParameter(gammas) 
    nu    = _getParameter(nus) 
    alpha = 2.-beta*(1.+delta)
    eta   = 2.-gamma/nu


# O(N), N=infinity limit
class Oinf_3d(UniversalityClass):
    symm = "O(inf)"
    d    = 3
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()
    beta  = 1/2
    delta = 5
    alpha = 2.-beta*(1.+delta)
    nu    = (2.-alpha)/d
    gamma = 2. - alpha - 2*beta 
    eta   = 2. - gamma/nu


# 3d Ising model. There is a nice review article here: 10.1016/S0370-1573(00)00127-7.
# Some of the results were taken from tables 2 and 3 of that reference. 
# There they list Kc, yt, and yh. I used those values to compute Tc, nu,
# and beta, so there may be minor rounding issues. beta was extracted from yh taking
# correlations with nu into account. Some of the results come from high-temperature
# expansions. These are indicated with HT. Some results come from the conformal bootstrap,
# indicated CBS. Otherwise they come from FSS analysis of MCMC simulations.
class Z2_3d(UniversalityClass):
    symm = "Z_2"
    d    = 3
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    etas = {
        '10.1007/s10955-014-1042-7'     : gv.gvar('0.03631(3)'),      # 2014 CBS
        '10.1007/JHEP08(2016)036'       : gv.gvar('0.0362978(20)'),   # 2016 CBS
        '10.21468/SciPostPhys.14.5.135' : gv.gvar('0.036310(30)'),    # 2022 CBS
        '10.1007/JHEP03(2025)136'       : gv.gvar('0.036297612(48)'), # 2024 CBS
    }
    nus  = {
        '10.1051/jphys:01981004206078300' : gv.gvar('0.6305(16)'),      # 1981 HT
        '10.1088/0305-4470/16/15/023'     : gv.gvar('0.6309(40)'),      # 1983 HT
        '10.1007/BF01013953'              : gv.gvar('0.6301(16)'),      # 1990 HT
        '10.1016/0378-4371(94)90490-1'    : gv.gvar('0.62893(79)'),     # 1994
        '10.1088/0305-4470/28/22/007'     : gv.gvar('0.63012(79)'),     # 1995
        '10.1142/S0129183196000247'       : gv.gvar('0.6309(28)'),      # 1996
        '10.1103/PhysRevB.56.8212'        : gv.gvar('0.6341(20)'),      # 1997 HT
        '10.1103/PhysRevB.58.11552'       : gv.gvar('0.63151(80)'),     # 1998 HT
        '10.1142/S0129183198000157'       : gv.gvar('0.6301(48)'),      # 1998 HT
        '10.1088/0305-4470/30/1/006'      : gv.gvar('0.6309(12)'),      # 1997
        '10.1103/PhysRevB.59.11471'       : gv.gvar('0.62980(52)'),     # 1999
        '10.1088/0305-4470/32/26/304'     : gv.gvar('0.62960(20)'),     # 1999
        '10.1142/S0129183199000929'       : gv.gvar('0.63032(56)'),     # 1999
        '10.1088/0305-4470/32/1/004'      : gv.gvar('0.62941(48)'),     # 1999
        '10.1103/PhysRevE.60.3526'        : gv.gvar('0.63002(23)'),     # 1999 HT
        '10.1103/PhysRevE.65.066127'      : gv.gvar('0.63012(16)'),     # 2002 HT
        '10.1007/s10955-014-1042-7'       : gv.gvar('0.62999(5)'),      # 2014 CBS
        '10.1007/JHEP08(2016)036'         : gv.gvar('0.629971(4)'),     # 2016 CBS
        '10.21468/SciPostPhys.14.5.135'   : gv.gvar('0.630001(60)'),    # 2022 CBS
        '10.1007/JHEP03(2025)136'         : gv.gvar('0.62997097(12)'),  # 2024 CBS
    }
    betas = {
        '10.1016/0378-4371(94)90490-1' : gv.gvar('0.3258(44)'),      # 1994
        '10.1088/0305-4470/28/22/007'  : gv.gvar('0.3267(10)'),      # 1995
        '10.1142/S0129183196000247'    : gv.gvar('0.3237(24)'),      # 1996
        '10.1103/PhysRevB.59.11471'    : gv.gvar('0.32643(37)'),     # 1999
        '10.1088/0305-4470/32/26/304'  : gv.gvar('0.32607(16)'),     # 1999
        '10.1142/S0129183199000929'    : gv.gvar('0.32682(38)'),     # 1999
        '10.1088/0305-4470/32/1/004'   : gv.gvar('0.32597(40)'),     # 1999
    }
    _statisticalConsistencyCheck(etas,'eta')
    _statisticalConsistencyCheck(nus,'nu')
    _statisticalConsistencyCheck(betas,'beta')

    eta   = _getParameter(etas)
    nu    = _getParameter(nus)
    beta  = _getParameter(betas)
    alpha = 2 - nu*d
    gamma = nu*(2 - eta)
    delta = nu*d/beta-1.


# 2d Ising model
class Z2_2d(UniversalityClass):
    """ 
    Onsager solution for 2d Z_2 class. 
    """
    symm = "Z_2"
    d    = 2
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    alpha = 0
    beta  = 1/8
    gamma = 7/4
    delta = 15
    nu    = 1
    eta   = 1/4


# 2d Potts q=3/ hard hexagon model 
class S3_2d(UniversalityClass):
    """ 
    Exact solution for 2d S_3 class from Baxter "Exactly Solved Models in Statistical Mechanics"
    """
    symm = "S_3"
    d    = 2
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    alpha = 1/3 
    beta  = 1/9
    gamma = 13/9 
    delta = 14
    nu    = 5/6
    eta   = 4/15


# 2d Potts q=4/ Ashkin-Teller model
class S4_2d(UniversalityClass):
    """ 
    Exact solution for 2d S_4 class from Baxter, "Exactly Solved Models in Statistical Mechanics"
    """
    symm = "S_4"
    d    = 2
    def __repr__(self) -> str:
        return super().__repr__()+':'+self.name()

    alpha = 2/3 
    beta  = 1/12
    gamma = 7/6
    delta = 15
    nu    = 2/3
    eta   = 1/4


class SpinModel:

    """ 
    Skeleton spin model from which all others inherit. A spin model is specified by its
    symmetry, dimension, lattice geometry, interaction, and external field. The symmetry and
    dimension pick out the universality class, which holds the critical exponents. The
    remaining details only affect non-universal quantities like the critical temperature.

    Literature values of Tc are collected in _Tcs, keyed by (geo, d, interaction). Each
    subclass gives its universality classes in _universality, keyed by d.
    """

    symm          = None
    conventions   = None
    _universality = {}
    _Tcs          = {}

    def __init__(self, d, geo='hypercubic', interaction='NN', h=0):
        """ 
        Args:
            d (int): Number of dimensions.
            geo (str, optional): Lattice geometry. Defaults to 'hypercubic'.
            interaction (str, optional): Which spins interact. Defaults to 'NN' (nearest neighbor).
            h (float, optional): External magnetic field. Defaults to 0.
        """
        checkType(int,d=d)
        checkDomain(geo,['hypercubic'])
        checkDomain(interaction,['NN'])
        self.d           = d
        self.geo         = geo
        self.interaction = interaction
        self.h           = h
        if h != 0:
            logger.TBRaise('No critical point for h != 0.')
        if d not in self._universality:
            logger.TBRaise(f'No universality class known for {self.symm} in d={d}.')
        self.univ        = self._universality[d]()
        key = (geo, d, interaction)
        if key in self._Tcs:
            self.Tcs = self._Tcs[key]
            self.Tc  = _getParameter(self.Tcs)
        else:
            self.Tcs = {}
            self.Tc  = None

    def __repr__(self) -> str:
        return "SpinModel:"+self.name()

    def name(self) -> str:
        return f"{self.d}d {self.geo} {self.interaction} {self.symm}"


def _checkTcs(Tcs):
    """ 
    Check each collection of literature Tc values in Tcs for statistical tension. A lone
    value, which may be exact, has nothing to be in tension with, so it is skipped.
    """
    for key in Tcs:
        if len(Tcs[key]) > 1:
            _statisticalConsistencyCheck(Tcs[key],f'Tc {key}')


class Ising(SpinModel):
    symm          = "Z_2"
    conventions   = "H = -J sum_<ij> s_i s_j - h sum_i s_i, s_i = +-1, k_B = J = 1"
    _universality = { 2 : Z2_2d,
                      3 : Z2_3d }

    # The d=3 results are summarized in 10.1016/S0370-1573(00)00127-7; see the comment above
    # Z2_3d for their provenance.
    _Tcs = {
        ('hypercubic', 2, 'NN') : {
            '10.1103/PhysRev.65.117'       : 2/np.log(1+np.sqrt(2)),     # Onsager 1944 exact
        },
        ('hypercubic', 3, 'NN') : {
            '10.1088/0305-4470/16/15/023'  : gv.gvar('4.51152(10)'),     # 1983 HT
            '10.1103/PhysRevB.29.4030'     : gv.gvar('4.51154(13)'),     # 1984
            '10.1103/PhysRevB.32.1720'     : gv.gvar('4.51162(11)'),     # 1985
            '10.1209/0295-5075/16/2/003'   : gv.gvar('4.511528(20)'),    # 1991
            '10.1143/JPSJ.60.1978'         : gv.gvar('4.511475(61)'),    # 1991
            '10.1016/0378-4371(93)90208-L' : gv.gvar('4.511658(81)'),    # 1993
            '10.1016/0378-4371(94)90490-1' : gv.gvar('4.511463(45)'),    # 1994
            '10.1088/0305-4470/28/22/007'  : gv.gvar('4.511524(20)'),    # 1995
            '10.1088/0305-4470/29/17/042'  : gv.gvar('4.511528(12)'),    # 1996
            '10.1142/S0129183196000247'    : gv.gvar('4.511516(20)'),    # 1996
            '10.1103/PhysRevE.54.2291'     : gv.gvar('4.51152(31)'),     # 1996
            '10.1103/PhysRevB.56.8212'     : gv.gvar('4.51135(18)'),     # 1997 HT
            '10.1103/PhysRevB.58.11552'    : gv.gvar('4.5115279(61)'),   # 1998 HT
            '10.1142/S0129183198000157'    : gv.gvar('4.511414(81)'),    # 1998 HT
            '10.1142/S0129183199000929'    : gv.gvar('4.511524(20)'),    # 1999
            '10.1103/PhysRevB.82.174433'   : gv.gvar('4.5115232(17)'),   # 2010  
        },
    }
    _checkTcs(_Tcs)


class Heisenberg(SpinModel):
    symm          = "O(3)"
    conventions   = "H = -J sum_<ij> S_i.S_j - h.sum_i S_i, |S_i| = 1, k_B = J = 1"
    _universality = { 3 : O3_3d }
    _Tcs = {
        ('hypercubic', 3, 'NN') : {
            '10.1103/PhysRevB.43.6087' : gv.gvar('1.44321(21)'),
            '10.1103/PhysRevB.48.936'  : gv.gvar('1.44300(21)'),
        },
    }
    _checkTcs(_Tcs)


def reweight(X, pRW, p0, S, returnNeff=False):
    """
    Reweight an observable X computed at a simulation point p0 to a nearby
    simulation point pRW. We assume the action depends linearly on the simulation
    parameter, i.e. S' ~ p S

    By the way, if you are going to pair this with a jackknife to estimate e.g.
    where a response function is maximized, make sure you pick enough reweighting
    points to properly resolve where the maximum is.

    The overlap diagnostic is the effective sample size N_eff = (sum w)^2/sum w^2,
    where w are the reweighting weights. It equals len(X) when pRW=p0 and drops
    toward 1 as a few configurations come to dominate. A small N_eff/len(X) means
    the distribution at pRW is poorly sampled at p0, and the result should not
    be trusted.

    Args:
        X (np.array): Measurements to reweight.
        pRW (float): Reweight to this target.
        p0 (float): Simulation point.
        S (np.array): Measurements of the action (extensive) divided by parameter p.
        returnNeff (bool, optional): Also return the effective sample size N_eff. Defaults to False.

    Returns:
        float: Reweighted expectation value of X. If returnNeff, returns (float, float),
        the reweighted expectation value of X and N_eff.
    """
    checkType(np.ndarray,X=X)
    checkType(np.ndarray,S=S)
    checkType(bool,returnNeff=returnNeff)
    arg = (pRW-p0)*S
    # Subtracting by np.max(arg) is a trick to avoid overflow and improve
    # numerical stability.
    Z_i = np.exp( arg-np.max(arg) )
    Z   = np.sum(Z_i)
    XRW = np.sum(X*Z_i/Z)
    if returnNeff:
        Neff = Z**2/np.sum(Z_i**2)
        return XRW, Neff
    return XRW

