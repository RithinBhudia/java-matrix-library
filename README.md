# Java Matrix Library

A small Java project exploring matrix operations, LU decomposition, and a Monte Carlo experiment on random determinants. It is based on numerical-programming concepts I first encountered during university study, reorganised here as a standalone project.

`GeneralMatrix` is a dense matrix backed by a two-dimensional array. `TriMatrix` represents a square tridiagonal matrix with three arrays: its main, upper, and lower diagonals. This takes `3n - 2` values instead of `n^2`, and lets tridiagonal matrix multiplication use only the relevant entries in each row.

The library supports element access, addition, scalar and matrix multiplication, random filling, copying, and determinants. `GeneralMatrix` computes determinants from a packed LU decomposition with scaled partial pivoting. `TriMatrix` uses its specialised tridiagonal LU calculation, where the lower diagonal stores the L multipliers and the main/upper diagonals store U. If a non-singular tridiagonal matrix has a zero LU pivot, its determinant uses the equivalent tridiagonal recurrence instead.

`DeterminantExperiment` generates random matrices, calculates determinant variances using running statistics (so it does not keep samples), and writes a CSV comparison for increasing dense and tridiagonal sizes.

## Build and run

From the project root (with Java 11 or newer), compile the application and tests:

```sh
javac -d out src/*.java tests/MatrixTests.java
```

Run the tests:

```sh
java -cp out MatrixTests
```

Run the experiment. The optional arguments are maximum size, samples per size, and output CSV path:

```sh
java -cp out DeterminantExperiment 10 10000 results/determinant-variance.csv
```

Without arguments it uses sizes 2 through 10, 10,000 samples per size, and writes `results/determinant-variance.csv`.

## Layout

```text
src/      matrix classes and determinant experiment
tests/    simple dependency-free test runner
results/  generated CSV output
```
