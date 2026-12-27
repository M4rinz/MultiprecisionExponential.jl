```@meta
CurrentModule = MultiprecisionExponential
```

# MultiprecisionExponential

Documentation for [MultiprecisionExponential](https://github.com/M4rinz/MultiprecisionExponential.jl).


## Installation
To install `MultiprecisionExponential.jl`, launch Julia then
```julia
using Pkg
Pkg.add("MultiprecisionExponential")
```

## Example
```julia
using MultiprecisionExponential

A = rand(2,2)

Y_53 = exp_mp(A)
Y256 = exp_mp(A, working_precision=256)
```

## References
**Article:**
> M. Fasi and N. J. Higham, An Arbitrary Precision Scaling and Squaring Algorithm for the Matrix Exponential
> SIAM J. Matrix Anal. Appl., Vol. 40.4 (2019), pp.1233-1256.
> [doi: 10.1137/18M1228876](https://doi.org/10.1137/18M1228876)

**Original MATLAB implementation** at [this link](https://github.com/mfasi/mpexpm).

