# Statistical Physics

This module collects some basic methods and classes related to statistical physics.
These can be imported from `latqcdtools.physics.statisticalPhysics`.

## Critical exponents

There is a base `UniversalityClass` object from which all universality classes inherit. It holds critical exponents
as attributes along with an `exponentSummary()` method that prints to screen all critical exponents. If you want to
access 3-$d$, $\mathbb{Z}_2$ critical exponents, you can simply use, e.g.
```Python
univ = Z2_3d()
univ.alpha
```

## Spin models

Critical temperatures are not universal: they depend on the lattice geometry, which spins
interact, and so on. They are therefore attached to `SpinModel` objects rather than to
universality classes. A spin model is specified by its dimension, lattice geometry, interaction,
and external field, e.g.
```Python
model = Ising(d=3, geo='hypercubic', interaction='NN', h=0)
model.Tc          # weighted average of literature values
model.Tcs         # the literature values themselves, keyed by DOI
model.univ.nu     # critical exponent of its universality class
model.conventions # Hamiltonian and units in which Tc is given
```
The geometry defaults to `'hypercubic'` and the interaction to nearest neighbor (`'NN'`), so
`Ising(d=3)` gives the same thing. Currently `Ising` (in 2 and 3 dimensions) and `Heisenberg`
(in 3 dimensions) are implemented. If no literature value of $T_c$ has been collected for a
model, its `Tc` is `None`.

## Reweighter

There is also a basic reweighter. Here we give a basic example to reweight a magnetic susceptibility:

```Python
def RWSUSC(data,xRW,x0) -> float:
    """ Reweight the susceptibility. The susceptibility is an observable that is
    defined in terms of expectation values. At the same time, we think of the
    reweight() method as a redefined expectation value.

    Args:
        data (list): a list [M, E] 
        xRW (float): the point we are RWing to 
        x0 (float): the starting point (plays role 1/T)

    Returns:
        float: reweighted susceptibility 
    """
    X = data[0]
    S = data[1]
    return x0*( reweight(X**2,xRW,x0,S) - reweight(X,xRW,x0,S)**2 )
```
