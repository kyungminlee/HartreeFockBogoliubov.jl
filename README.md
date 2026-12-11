# HartreeFockBogoliubov

*A Hartree-Fock-Bogoliubov solver for Julia.*

| **Documentation** | **Build Status** | **Code Coverage** |
|:-----------------:|:----------------:|:-----------------:|
| [![**STABLE**][docs-stable-img]][docs-stable-url] [![**DEV**][docs-dev-img]][docs-dev-url] | [![Build][githubaction-img]][githubaction-url] | [![Code Coverage][codecov-img]][codecov-url] |

## Overview

HartreeFockBogoliubov.jl is a [Julia](https://julialang.org) package for solving interacting fermion Hamiltonian using Hartree-Fock-Bogoliubov (HFB) approach. This project aims to assist fast development of HFB solver for a generic interacting Hamiltonian.

## Installation

The package is registered in [KyungminLeeRegistry](https://github.com/kyungminlee/KyungminLeeRegistry.jl).

```julia-repl
pkg> registry add https://github.com/kyungminlee/KyungminLeeRegistry.jl.git
pkg> add HartreeFockBogoliubov
```

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: http://kyungminlee.org/HartreeFockBogoliubov.jl/stable
[docs-dev-img]: https://img.shields.io/badge/docs-dev-blue.svg
[docs-dev-url]: http://kyungminlee.org/HartreeFockBogoliubov.jl/dev

[githubaction-img]: https://github.com/kyungminlee/HartreeFockBogoliubov.jl/actions/workflows/CI.yml/badge.svg?branch=main
[githubaction-url]: https://github.com/kyungminlee/HartreeFockBogoliubov.jl/actions/workflows/CI.yml

[codecov-img]: https://codecov.io/gh/kyungminlee/HartreeFockBogoliubov.jl/branch/main/graph/badge.svg
[codecov-url]: https://codecov.io/gh/kyungminlee/HartreeFockBogoliubov.jl
