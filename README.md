# linalg

Linear algebra for [cgr](https://github.com/AiseBouma/cgr): a package with a `Matrix` type of float numbers, and
Gaussian elimination to solve systems of linear equations and to get the reduced row echelon form, the rank, the
determinant, the inverse and the LU decomposition; least squares with a QR decomposition; the null space; the
Cholesky decomposition and the eigenvalues and eigenvectors of symmetric matrices; and the usual operations on
matrices and vectors.

## Use

In your project (the folder with `cgr.mod`, or where it will be):

```sh
cgrc get github.com/AiseBouma/linalg
```

```cgr
import "github.com/AiseBouma/linalg"

func main() {
	a := linalg.fromRows([][]float{
		[]float{2.0, 1.0, -1.0},
		[]float{-3.0, -1.0, 2.0},
		[]float{-2.0, 1.0, 2.0},
	}) else e {
		println(e)
		return
	}
	x := a.solve([]float{8.0, -11.0, -3.0}) else e {
		println(e) // for example "linalg.solve: the matrix is singular"
		return
	}
	println(x) // [2 3 -1], up to rounding
}
```

`examples/solve` is a complete program, and `examples/fit` fits a line and a parabola through points. `examples/aoc2025day10` solves part 2 of day 10 of Advent of Code 2025 with
`solveAll`: a system of equations with free variables, of which it tries the values. `cgrc doc` shows the documentation of the package from within your project.

## What it has

| | |
|---|---|
| `linalg.new(rows, cols)`, `linalg.identity(n)`, `linalg.fromRows(rows)`, `linalg.fromCols(cols)` | make a matrix: zeros, the identity, or from rows or columns (an error if they differ in length) |
| `m.numRows()`, `m.numCols()`, `m.at(i, j)`, `m.set(i, j, v)` | its size and values (positions from 0; a panic outside the matrix) |
| `m.row(i)`, `m.col(j)`, `m.toRows()`, `m.copy()`, `println(m)` | a row, a column, all rows, a copy, the matrix row by row |
| `m.transpose()`, `m.add(o)`, `m.sub(o)`, `m.scale(k)` | new matrices: the transpose, the sum, the difference, every value times `k` |
| `m.mul(o)`, `m.mulVec(v)` | the product with a matrix or a vector (a panic if the sizes do not fit, also for `add` and `sub`) |
| `m.equals(o)`, `m.trace()` | exactly the same size and values; the sum of the diagonal (`Result<float, string>`) |
| `linalg.dot(a, b)`, `linalg.norm(v)` | for vectors (`[]float`): the dot product, the length |
| `m.solve(b)` | the `x` with `m x = b`, for a square matrix that is not singular: `Result<[]float, string>` |
| `m.solveAll(b)` | all solutions of `m x = b`, for a matrix of any shape: `Result<Solutions, string>`, an error if there is none |
| `s.particular`, `s.basis`, `s.free`, `s.at(t)` | with `Solutions`: one solution, a basis of the null space (one vector per free variable), the columns of the free variables, and the solution with the free variables `t` |
| `m.rref()` | the reduced row echelon form (a new matrix) |
| `m.rank()` | the number of linearly independent rows |
| `m.pivots()` | the columns of the pivots of the echelon form; the others are the free variables |
| `m.nullSpace()` | a basis of the null space: the vectors x with `m x = 0`, one per free variable |
| `m.det()` | the determinant, for a square matrix: `Result<float, string>` |
| `m.inverse()` | the inverse, for a square matrix that is not singular: `Result<Matrix, string>` |
| `m.lu()` | the LU decomposition P A = L U, for a square matrix: `Result<LU, string>` |
| `f.solve(b)`, `f.det()`, `f.singular()` | with an `LU`: solve A x = b by substitution only, the determinant, whether A is singular |
| `f.l()`, `f.u()`, `f.p()`, `f.permutation()` | the factors L (ones on the diagonal), U and P, and P as positions: row i of P A is row `permutation()[i]` of A |
| `m.leastSquares(b)` | the `x` for which `m x` is as close to `b` as can be, for at least as many rows as columns (independent columns): `Result<[]float, string>` |
| `m.qr()` | the QR decomposition A = Q R with Householder reflections: `Result<QR, string>` |
| `f.q()`, `f.r()`, `f.fullRank()`, `f.solve(b)` | with a `QR`: Q (orthonormal columns), R (upper triangular), whether the columns are independent, the least squares solution |
| `m.cholesky()` | the Cholesky decomposition A = L Lᵀ, for a symmetric positive definite matrix: `Result<Cholesky, string>` (an error says which it is not) |
| `f.l()`, `f.solve(b)`, `f.det()` | with a `Cholesky`: L, solve A x = b, the determinant |
| `m.eigenSymmetric()` | the eigenvalues and eigenvectors of a symmetric matrix, by the Jacobi method: `Result<Eigen, string>` |
| `e.values`, `e.vectors` | with `Eigen`: the eigenvalues from small to large, and the eigenvectors as the columns of a matrix (orthonormal) |

`solve` gives a solution only when it is the only one. When there are free variables (more unknowns than independent
equations), `solveAll` describes all solutions: every solution is `s.particular` plus a combination of the vectors of
`s.basis`. For x + 2y = 3 and 2x + 4y = 6 that is particular `[3 0]` and basis `[[-2 1]]`: the solutions are
(3 − 2t, t), and `s.at([]float{t})` gives one.

`leastSquares` is for more equations than unknowns that do not fit exactly, such as fitting a line or a curve through
measured points (`examples/fit`). It uses a QR decomposition rather than the normal equations AᵀA x = Aᵀb, which lose
about half of the precision.

For a symmetric matrix, `cholesky` solves twice as fast as `lu`, and its error tells whether the matrix is positive
definite. `eigenSymmetric` gives A v = λ v for each eigenvalue λ = `e.values[k]` and its eigenvector v =
`e.vectors.col(k)`, so A = V diag(λ) Vᵀ: what principal component analysis, vibration modes and the spectra of graphs
need. Matrices that are not symmetric can have complex eigenvalues; those are not in linalg (yet).

To solve the same matrix for many right-hand sides, make the LU decomposition once and call its `solve` for each: the
elimination costs about n³ steps, each substitution only n².

Most functions use Gaussian elimination (`leastSquares`, `qr`, `cholesky` and `eigenSymmetric` do not) with **partial pivoting**: in each column the row with the largest absolute value
becomes the pivot, which keeps rounding errors small. A pivot counts as zero when it is at most `linalg.EPSILON`
(1e-12) times the largest absolute value in the matrix (at least 1) times its largest dimension; so a matrix that is
singular up to rounding is reported as singular (by `solve`, `inverse` and `LU.solve`), has a lower rank and
determinant 0. The same tolerance on the diagonal of R decides whether `leastSquares` finds the columns linearly
dependent.

## Development

`cgrc test .` runs the tests, `cgrc fmt -l .` checks the formatting. CI does both with the `cgrc` of a cgr release, and
runs each example against its `main.out`.

## License

Public domain ([The Unlicense](LICENSE)), as cgr.
