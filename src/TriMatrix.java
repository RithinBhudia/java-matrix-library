/** A square matrix that stores only its three non-zero diagonals. */
public class TriMatrix extends Matrix {
    private double[] diagonal;
    private double[] upperDiagonal;
    private double[] lowerDiagonal;

    public TriMatrix(int dimension) {
        super(dimension, dimension);
        if (dimension <= 0) {
            throw new MatrixException("Matrix dimension must be greater than zero");
        }
        diagonal = new double[dimension];
        upperDiagonal = new double[dimension - 1];
        lowerDiagonal = new double[dimension - 1];
    }

    /** Creates an independent copy while retaining tridiagonal storage. */
    public TriMatrix(TriMatrix second) {
        this(second.iDim);
        for (int i = 0; i < iDim; i++) {
            diagonal[i] = second.diagonal[i];
        }
        for (int i = 0; i < iDim - 1; i++) {
            upperDiagonal[i] = second.upperDiagonal[i];
            lowerDiagonal[i] = second.lowerDiagonal[i];
        }
    }

    public double getIJ(int i, int j) {
        checkIndex(i, j);
        if (i == j) {
            return diagonal[i];
        }
        if (i + 1 == j) {
            return upperDiagonal[i];
        }
        if (i - 1 == j) {
            return lowerDiagonal[j];
        }
        return 0.0;
    }

    public void setIJ(int i, int j, double value) {
        checkIndex(i, j);
        if (i == j) {
            diagonal[i] = value;
        } else if (i + 1 == j) {
            upperDiagonal[i] = value;
        } else if (i - 1 == j) {
            lowerDiagonal[j] = value;
        } else {
            throw new MatrixException("Cannot store an entry outside the three diagonals");
        }
    }

    public double determinant() {
        try {
            TriMatrix decomposition = LUdecomp();
            double determinant = 1.0;
            for (int i = 0; i < iDim; i++) {
                determinant *= decomposition.diagonal[i];
            }
            return determinant;
        } catch (MatrixException exception) {
            double determinant = determinantByRecurrence();
            if (determinant == 0.0) {
                throw new MatrixException("Matrix is singular");
            }
            return determinant;
        }
    }

    /**
     * Returns the packed tridiagonal LU decomposition. The lower diagonal
     * contains the L multipliers; the main and upper diagonals belong to U.
     */
    public TriMatrix LUdecomp() {
        TriMatrix decomposition = new TriMatrix(this);
        for (int i = 0; i < iDim - 1; i++) {
            if (decomposition.diagonal[i] == 0.0) {
                throw new MatrixException("Matrix is singular or has a zero LU pivot");
            }
            decomposition.lowerDiagonal[i] /= decomposition.diagonal[i];
            decomposition.diagonal[i + 1] -= decomposition.lowerDiagonal[i]
                    * decomposition.upperDiagonal[i];
        }
        if (decomposition.diagonal[iDim - 1] == 0.0) {
            throw new MatrixException("Matrix is singular");
        }
        return decomposition;
    }

    public Matrix add(Matrix second) {
        if (second.iDim != iDim || second.jDim != jDim) {
            throw new MatrixException("Matrix dimensions must be equal for addition");
        }
        GeneralMatrix sum = new GeneralMatrix(iDim, jDim);
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                sum.setIJ(i, j, getIJ(i, j) + second.getIJ(i, j));
            }
        }
        return sum;
    }

    public Matrix multiply(Matrix matrix) {
        if (jDim != matrix.iDim) {
            throw new MatrixException("Matrices have incompatible dimensions for multiplication");
        }
        GeneralMatrix product = new GeneralMatrix(iDim, matrix.jDim);
        for (int i = 0; i < iDim; i++) {
            int firstColumn = Math.max(0, i - 1);
            int lastColumn = Math.min(jDim - 1, i + 1);
            for (int j = 0; j < matrix.jDim; j++) {
                double sum = 0.0;
                for (int k = firstColumn; k <= lastColumn; k++) {
                    sum += getIJ(i, k) * matrix.getIJ(k, j);
                }
                product.setIJ(i, j, sum);
            }
        }
        return product;
    }

    public Matrix multiply(double scalar) {
        TriMatrix product = new TriMatrix(iDim);
        for (int i = 0; i < iDim; i++) {
            product.diagonal[i] = diagonal[i] * scalar;
        }
        for (int i = 0; i < iDim - 1; i++) {
            product.upperDiagonal[i] = upperDiagonal[i] * scalar;
            product.lowerDiagonal[i] = lowerDiagonal[i] * scalar;
        }
        return product;
    }

    public void random() {
        for (int i = 0; i < iDim; i++) {
            diagonal[i] = Math.random();
        }
        for (int i = 0; i < iDim - 1; i++) {
            upperDiagonal[i] = Math.random();
            lowerDiagonal[i] = Math.random();
        }
    }

    private void checkIndex(int i, int j) {
        if (i < 0 || j < 0 || i >= iDim || j >= jDim) {
            throw new MatrixException("Matrix index is out of bounds");
        }
    }

    // This recurrence handles the rare case where a non-singular matrix has a zero LU pivot.
    private double determinantByRecurrence() {
        if (iDim == 1) {
            return diagonal[0];
        }
        double previous = 1.0;
        double current = diagonal[0];
        for (int i = 1; i < iDim; i++) {
            double next = diagonal[i] * current
                    - lowerDiagonal[i - 1] * upperDiagonal[i - 1] * previous;
            previous = current;
            current = next;
        }
        return current;
    }
}
