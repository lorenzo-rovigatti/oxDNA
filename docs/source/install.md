# Installation

## Requirements

The code requires [CMake](https://cmake.org/) >= 3.15 and a c++-14-compliant `g++` (any version >= 4.9 *should* work). Compilation works with current versions (14.0) of Apple `clang` but this has not been thoroughly tested. The code should be also compilable with the Intel compiler (with the `-DIntel=ON` `cmake` flag, see below), although this has not been tested with newer oxDNA versions.

### CUDA

Compiling with CUDA support requires CMake >= 3.17 and a CUDA toolkit >= 10. CMake >= 3.18 is strongly recommended, since older versions fall back to CMake's deprecated `FindCUDA` module. Compiling with CUDA >= 13 requires a c++-17-compliant compiler (*e.g.* `g++` >= 7), since the C++17 standard is enabled automatically when such a CUDA version is detected. If your current setup cannot meet these requirements we advise you to use [older versions of oxDNA](https://sourceforge.net/projects/oxdna/files/).

### Python bindings

Compiling with the Python bindings (`oxpy`) enabled requires a working Python3 installation comprising both binaries and include files. On Debian-derived Linux distros these come with the package `python3-dev`.  `oxpy` and OxDNA Analysis Tools require Python version 3.11 or newer. See [below](#using-oxpy-with-old-python-versions) if you do not have access to Python >= 3.11 and woud like to use `oxpy`

## Compiling oxDNA

Clone the [repo](https://github.com/lorenzo-rovigatti/oxDNA.git) or extract the oxDNA archive and then:

```bash
cd oxDNA         # enter the oxDNA folder
mkdir build      # create a new build folder. It is good practice to compile out-of-source
cd build
cmake ..         # here you can specify additional options, see next section
make -j4         # compile oxDNA. The -jX make option makes it compile the code in parallel by using X threads.
```

At the end of the compilation three executables (*oxDNA*, *DNAnalysis* and *confGenerator*) will be placed in the `build/bin` directory. 

Compiling with Python bindings will also generate an `oxpy` package in the `build/oxpy` directory that can be imported in Python. Running `make install` will attempt to copy the package (as well as `oxDNA_analysis_tools`) to the `pip`'s module directory. The specific location will depend on your system's settings. We advise you to use [virtual environments](https://docs.python.org/3/tutorial/venv.html) (see *e.g.* [pipenv](https://docs.pipenv.org/) or [conda](https://conda.io/projects/conda/en/latest/user-guide/getting-started.html)) to avoid conflicts with other packages and/or dependency and permission issues.

### Updating a local copy

If you cloned the repository to install oxDNA, your local copy can be updated with the following commands:

```bash
cd oxDNA        # enter the oxDNA folder
git pull        # use git to synchronize your repo with the online one
cd build        # enter the build folder (see above)
make -j4        # compile the updated source
```

If you also want to update `oxpy` and `OAT` don't forget to run `make install` after the compilation.

### CMake options

* `-DCUDA=ON` Enables CUDA support
* `-DCUDA_COMMON_ARCH=ON` Choose the target CUDA compute architecture based on the nvcc version. Set it to off to autodetect the CUDA compute arch GPU installed.
* `-DDebug=ON` Compiles with debug symbols and without optimisation flags
* `-DG=ON` Compiles with debug symbols + optimisation flags
* `-DINTEL=ON` Uses INTEL's compiler suite
* `-DMPI=ON` Compiles oxDNA with MPI support
* `-DSIGNAL=OFF` Handling system signals is not always supported. Set this flag to OFF to remove this feature
* `-DMOSIX=ON` Makes oxDNA compatible with MOSIX
* `-DDOUBLE=OFF` Set the numerical precision of the CPU backends to `float`
* `-DCUDA_DOUBLE=ON` Set the numerical precision of the CUDA backends to `double`, which is not compatible with the `mixed` precision.
* `-DNATIVE_COMPILATION=ON` Set to `OFF` to compile without the `-march=native` flag. This may be required when compiling binaries to be used elsewhere
* `-DJSON_ENABLED=On` Set to `OFF` to compile without JSON support, disabling the possibility of initialising external forces and/or observables from a JSON file. Disabling JSON can sometimes help with compiling with older compilers
* `-DZSTD_ENABLED=Off` Set to `ON` to enable on-the-fly [zstd](https://github.com/facebook/zstd) compression of any oxDNA output (configurations and trajectories included). If set to `ON`, if CMake cannot find a working zstd installation will attempt to download and compile a local version against which oxDNA will be linked. More details about trajectory compression can be found [here](./configurations.md).
* `-DLEGACY_CODE=Off` Set to `On` to compile rarely used legacy features, including the DNA2 `salt_extrapolation` observable.

````{important}
When compiling with CUDA with newer CMake versions (> 3.18), you may have to specify the location of `nvcc` by hand with `-DCMAKE_CUDA_COMPILER=/path/to/nvcc`. If doing so results in CMake errors, you may also have to manually specify a C/C++ compiler compatible with the current CUDA install, which can be done by exporting the following environment variables prior to calling CMake:

```bash
export CC=gcc-9
export CXX=g++-9
export CUDAHOSTCXX=g++-9
```
````

The following options pertain to `oxpy`:

* `-DPython=ON` Enables Python bindings
* `-DOxpySystemInstall=On` By default `oxpy` is installed in the current user's home directory. By enabling this option `oxpy` will be installed as a system-wide package. It may require superuser privileges (unless using Conda environments. See below.).
* `-DOxpyVersionOverride=On` The `Python` option installs both `oxpy` and `oat`. `Oat`, however has more stringent Python version requirements than `oxpy` (3.11 vs 3.8). This flag skips the Python version check and the `oat` installation, allowing `oxpy` installation in older Python versions. See also [Using oxpy with old Python versions](#using-oxpy-with-old-python-versions).

When `cmake` looks for Python executables, it searches first for `python`, and if that's not found, for `python3`. `make install` then runs `python(3) -m pip install` to install `oxpy` and `oat` with the Python executable found by Cmake. If the `-DOxpySystemInstall=On` option is not chosen, the `pip` command will use the `--user` flag, which will (with default settings) install the two libraries in `$HOME/.local/bin/`, which is not on the `$PATH`. If your default Python is something you installed (e.g via `conda`), `-DOxpySystemInstall=On` is necessary to correctly install the Python libraries. On shared systems (e.g HPC systems), it should not be set, as you may not have write access to the shared Python's `site-packages` directory.

### make targets

* `make` compiles oxDNA
* `make install` Copies the `oxpy` and `oxDNA_analysis_tools` packages to Python's package folder making the two packages importable with Python. 
* `make rovigatti` Compiles the observables and interactions in contrib/rovigatti
* `make romano` Compiles the observables and interactions in contrib/romano

#### CMake compiler choice

CMake searches your $PATH for compatible C and C++ compilers and uses the first ones it finds. If you want to use a different set than the default, you can override the compiler choice as follows:

```bash
cmake -DCMAKE_C_COMPILER=/path/to/gcc -DCMAKE_CXX_COMPILER=path/to/g++ ..
```

#### `oxpy` and oxDNA Analysis Tools

* When running `make` if you run into a problem at the end of compilation where it cannot find `python.h`, this means that you don't have the Python developer kit installed. See [this StackOverflow answer](https://stackoverflow.com/a/21530768/9738112) on how to install with a variety of package managers. If you do have it installed, see the next bullet point.
* When compiling with the Python bindings enabled CMake will sometimes choose the wrong Python binary and/or include files, resulting in a failed compilation. If this happens the correct paths can be directly as follows:

```bash
cmake -DPython=ON -DPYTHON_INCLUDE_DIR=/path/to/python/include/dir -DPYTHON_EXECUTABLE=/path/to/python/binary ..
```

If you are using conda environments, the paths should look something like:  

 * Include: `$HOME/anaconda3/envs/py311/include/python3.11`
 * Executable: `$HOME/anaconda3/envs/py311/bin/python`

This is particularly a problem if you are running in a base Conda environment on MacOS. In this case, the cmake command should look something like:

```
cmake -DPython=1 -DPYTHON_EXECUTABLE=$HOME/miniconda3/bin/python -DPYTHON_INCLUDE_DIRS=$HOME/miniconda3/include/python3.11 ..
```
* If you get an error regarding the number of bytes in the `numpy.array` header, this happens when the version of Numpy on your system doesn't match the version that pip downloads from PyPi when installing `oxDNA_analysis_tools` with its isolated environment (most commonly because you installed Numpy using Conda which tends to be a few versions behind PyPi). To fix this, either update your version of Numpy or try to install just `OAT` without build isolation:
  `python -m pip install ./analysis --no-build-isolation`
* Sometimes installation will fail with `TypeError: expected string or bytes-like object`. This error is usually caused by older versions of either `oxpy` or `oxDNA-analysis-tools` somewhere in your `$PATH`. Remove them with `pip uninstall oxpy` and `pip uninstall oxDNA-analysis-tools` and try installing again.

## Known issues

* An `illegal instruction` is sometimes issued when the code is compiled on a CPU architecture and run on another, or when specific combinations of CPU architecture and compiler are used. Invoke CMake with `-DNATIVE_COMPILATION=Off` and re-compile the code to fix the issue.
* When compiling oxDNA with Python support on Microsoft's WSL, if the local repository is downloaded in Windows (*i.e.*, outside WSL), tests and analysis scripts may fail (see [this issue](https://github.com/lorenzo-rovigatti/oxDNA/issues/122#issue-2499923060)). To avoid these problems, clone the repository directly within the WSL environment.
* The `oxpy` installation may fail with a `Built wheel for oxpy is invalid: Wheel has unexpected file name` warning in some specific cases (see [here](https://github.com/lorenzo-rovigatti/oxDNA/issues/137) for an example, where updating `setuptools` solved the issue).
* A list of other known issues can be browsed online [here](https://github.com/lorenzo-rovigatti/oxDNA/issues).


## Using `oxpy` with old Python versions

`oxpy` interfaces with oxDNA using [Pybind11](https://github.com/pybind/pybind11). In September 2023 we updated the version of pybind11 included with oxDNA from 2.2 to 2.11 due to changes to the Python C API which made older versions of Pybind11 incompatible with the current Python 3.11. This new version of pybind11 is only compatible with Python > 3.8. If, for some reason, you need to use an older version of Python 3 and cannot install a newer version in a virtual environment via, for example, [Conda](https://docs.conda.io/projects/miniconda/en/latest/miniconda-install.html), this can be done by using an older version of pybind11. 

After a change to the oxpy `pypoject_cmake.toml` in December 2025, installing oxpy now requires `setuptools` v61 or newer, which requires at least Python 3.7. To install oxpy with Python 3.7:

1. Get an old version of Pybind11 from the [releases page](https://github.com/pybind/pybind11/releases?page=1) of their GitHub, or use the `pybind11_2.2.4.tgz` file that can be found in the `oxDNA/legacy/` folder.
2. Remove `oxDNA/src/oxpy/pybind11/` and replace it with the unzipped folder you just downloaded or copied, making sure you rename the folder to `pybind11`.
3. Make sure your version of `setuptools` version is >=61.0.0 
4. Compile with `-DOxpyVersionOverride`: 
```shell
cmake -DPython=1 -DOxpyVersionOverride=1 .. 
make -j4 
make install
```

**Note: Tested on a MacOS system with Python 3.6 in a Conda environment**
 
## Testing

* `make test_run` runs quick tests to check that oxDNA has been correctly compiled, and that the core interactions (`DNA2`, `RNA2` and `NA`) compute the energy contributions in a nicked double strand correctly.
* `make test_quick` runs longer tests to check that oxDNA works.
* `make test_oxpy` checks that the Python bindings work.
* `make test` runs all sets of tests above.
* `oat config` will check all dependencies for `OAT`
* In `oxDNA/analysis/tests` there is a shell script, `test.sh` which will test your `OAT` installation.
