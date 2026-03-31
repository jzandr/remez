# The Remez Algorithm

This is an implementation of a generalized Remez algorithm.
Its purpose is to approximate a function by a continued fraction
such that the relative error equioscillates.

![Relative error](rel_err_tan_9.svg)

## Building

This project uses the [Ninja build system](https://ninja-build.org/).
Simply run
```sh
ninja
```
to build the source and tests in the `build/` directory.

Then 
```sh
./build/tremez
```
runs the algorithm to approximate $\tan$ on the interval $[-1,1]$
with a continued fraction with 9 coefficients.

The plots can be generated with
```sh
python python/rel_err.py rel_err_tan_9.npy
```
and
```sh
python python/log.py log_tan_9.npy
```
