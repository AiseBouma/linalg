# linalg

Linear algebra for [cgr](https://github.com/AiseBouma/cgr): a package with a `Matrix` type of float numbers, and
Gaussian elimination to solve systems of linear equations and to get the reduced row echelon form, the rank and the
determinant.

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

`examples/solve` is a complete program. `cgrc doc` shows the documentation of the package from within your project.

## What it has

| | |
|---|---|
| `linalg.new(rows, cols)`, `linalg.identity(n)`, `linalg.fromRows(rows)` | make a matrix: zeros, the identity, or from rows (an error if they differ in length) |
| `m.numRows()`, `m.numCols()`, `m.at(i, j)`, `m.set(i, j, v)` | its size and values (positions from 0; a panic outside the matrix) |
| `m.row(i)`, `m.toRows()`, `m.copy()`, `m.mulVec(v)`, `println(m)` | a row, all rows, a copy, the product with a vector, the matrix row by row |
| `m.solve(b)` | the `x` with `m x = b`, for a square matrix that is not singular: `Result<[]float, string>` |
| `m.rref()` | the reduced row echelon form (a new matrix) |
| `m.rank()` | the number of linearly independent rows |
| `m.det()` | the determinant, for a square matrix: `Result<float, string>` |

All of them use Gaussian elimination with **partial pivoting**: in each column the row with the largest absolute value
becomes the pivot, which keeps rounding errors small. A pivot counts as zero when it is at most `linalg.EPSILON`
(1e-12) times the largest absolute value in the matrix (at least 1) times its largest dimension; so a matrix that is
singular up to rounding is reported as singular, has a lower rank and determinant 0.

## Development

`cgrc test .` runs the tests, `cgrc fmt -l .` checks the formatting. CI does both with the `cgrc` of a cgr release, and
runs the example against `examples/solve/main.out`.

## License

Public domain ([The Unlicense](LICENSE)), as cgr.
