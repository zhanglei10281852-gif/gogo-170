# Isochron

Isochron reads the analytical tables a geochronology laboratory produces and
works the ages out of them. It is a plain Go command line tool with no
dependencies outside the standard library and no network access of its own.

Three calculations sit at the centre of it:

1. **The line.** An isochron is a line through analyses whose x and y are both
   measured isotope ratios, both uncertain, and often correlated because they
   share a denominator. Ordinary least squares assumes x is exact and therefore
   biases the slope, and the slope is the age. The fit here is the iterative
   least-squares solution for correlated errors in both coordinates, which
   reduces to weighted least squares on y as the x uncertainties go to zero.
2. **The age.** An isochron slope is the accumulated daughter-to-parent ratio, so
   the slope equals `exp(lambda*t) - 1` and the age is `ln(1 + slope) / lambda`.
   Writing the age as `slope/lambda` is only the first term of that logarithm: it
   is close for a young rock and about 90 Ma wrong at 3.6 Ga.
3. **The plateau.** An argon step-heating run gives an apparent age per heating
   step. A well behaved sample gives a run of adjacent steps that agree within
   uncertainty and between them release most of the gas; that run is the plateau
   and its weighted mean is the age. A sample with no plateau is reported as
   having none rather than averaged anyway.

An MSWD accompanies every result, because a slope without one says nothing about
whether the analyses actually lie on a single line.

## Layout

| package            | what it owns                                                      |
| ------------------ | ----------------------------------------------------------------- |
| `internal/quant`   | a value with its one-sigma uncertainty, and the propagation rules |
| `internal/york`    | the two-error least-squares line, its uncertainties and its MSWD  |
| `internal/decay`   | the decay systems, their constants, and slope-to-age conversion   |
| `internal/plateau` | reading an argon step-heating run and finding its plateau         |
| `internal/suite`   | parsing analytical tables and holding a suite of analyses         |
| `internal/dataset` | the tables the tool ships with                                    |
| `internal/report`  | turning a fit or a run into the text a geochronologist reads      |
| `internal/cli`     | the command line                                                  |

## Running it

```
go build -o isochron ./cmd/isochron

isochron systems                      # the tabulated decay systems
isochron datasets                     # the tables the tool ships with
isochron show    -dataset amitsoq     # a table as it was read
isochron fit     -dataset amitsoq -residuals
isochron report  -dataset chondrite
isochron check   -dataset basalt      # fit, drop the worst analysis, fit again
isochron plateau -dataset stepheat
isochron age     -system rb-sr -slope 0.05157103 -slope-error 0.00002959
```

Any command that takes `-dataset` also takes `-file`, so a laboratory's own run
sheet can be read directly.

Exit codes are 0 for a clean answer, 1 for a calculation that could not be
completed (a table that cannot be fitted, a run with no plateau) and 2 for a
command line that could not be understood.

## Table format

Header lines start with a hash and carry `key: value` pairs; everything else is a
row. An isochron table has five or six columns, the sixth being the correlation
coefficient between x and y:

```
# name: Amitsoq gneiss
# system: rb-sr
# label  x=87Rb/86Sr  sigma_x  y=87Sr/86Sr  sigma_y  [r]
AG-1  0.512  0.00026  0.726972  0.000040
```

A step-heating run declares `kind: stepheat` and has four columns, with the share
of 39Ar as a percentage and the ages in Ma:

```
# kind: stepheat
# label  39Ar%  age_Ma  sigma_Ma
790C    9.8  316.2  2.4
```

The numbers are read as they are written. Whether a table can be fitted or dated
is decided further on: a laboratory may hold data for a decay system this tool
has no constant for, and such a table is still worth reading — the line can be
fitted, it simply cannot be turned into an age.

## Container

```
docker build -t isochron .
docker run --rm isochron fit -dataset amitsoq
```

The image is built from `golang:1.22` and shipped `FROM scratch` with a single
static binary, running as an unprivileged user. The build stage runs `go vet` and
the tests, so an image only exists if the tool passes both.
