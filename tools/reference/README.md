# Original C++ likelihood

`dipmix.cpp` is the likelihood used before the RTMB implementation. It is kept
only for checking the change to R. The `tools` directory is excluded from the
package build, so this source is not compiled when dipmix is installed.

Run `Rscript tools/generate-rtmb-reference.R` from the package directory to
compile this source in a temporary directory and regenerate
`tests/testthat/fixtures/cpp-reference.rds`. This optional comparison needs TMB
and a C++ compiler; fitting and installing dipmix with RTMB do not compile this
file.

The saved reference contains joint densities, gradients, Hessians, Laplace
likelihoods and fitted estimates with uncertainty. It covers all 17 observation
families, the four binary links and a four-dimensional subject covariance.
The R tests compare the RTMB calculations with these saved values, so ordinary
testing needs no compilation of the archived model. The reference records the
TMB version and the source file's MD5 value.
