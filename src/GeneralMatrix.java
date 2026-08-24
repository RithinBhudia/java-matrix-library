/** A dense matrix stored in a two-dimensional array. */
public class GeneralMatrix extends Matrix {
    private double[][] values;

    public GeneralMatrix(int firstDim, int secondDim) {
        super(firstDim, secondDim);
        if (firstDim <= 0 || secondDim <= 0) {
            throw new MatrixException("Matrix dimensions must be greater than zero");
        }
        values = new double[firstDim][secondDim];
    }

    /** Creates an independent copy of a dense matrix. */
    public GeneralMatrix(GeneralMatrix second) {
        super(second.iDim, second.jDim);
        values = new double[iDim][jDim];
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                values[i][j] = second.values[i][j];
            }
        }
    }

    public double getIJ(int i, int j) {
        checkIndex(i, j);
        return values[i][j];
    }

    public void setIJ(int i, int j, double value) {
        checkIndex(i, j);
        values[i][j] = value;
    }

    public double determinant() {
        double[] sign = new double[1];
        GeneralMatrix decomposition = LUdecomp(sign);
        double determinant = sign[0];
        for (int i = 0; i < iDim; i++) {
            determinant *= decomposition.values[i][i];
        }
        return determinant;
    }

    public Matrix add(Matrix second) {
        if (second.iDim != iDim || second.jDim != jDim) {
            throw new MatrixException("Matrix dimensions must be equal for addition");
        }
        GeneralMatrix sum = new GeneralMatrix(iDim, jDim);
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                sum.values[i][j] = values[i][j] + second.getIJ(i, j);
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
            for (int j = 0; j < matrix.jDim; j++) {
                double sum = 0.0;
                for (int k = 0; k < jDim; k++) {
                    sum += values[i][k] * matrix.getIJ(k, j);
                }
                product.values[i][j] = sum;
            }
        }
        return product;
    }

    public Matrix multiply(double scalar) {
        GeneralMatrix product = new GeneralMatrix(iDim, jDim);
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                product.values[i][j] = values[i][j] * scalar;
            }
        }
        return product;
    }

    public void random() {
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                values[i][j] = Math.random();
            }
        }
    }

    /**
     * Returns the packed LU decomposition. Entries below the diagonal are L
     * multipliers and entries on or above it belong to U.
     */
    public GeneralMatrix LUdecomp(double[] sign) {
        if (jDim != iDim) {
            throw new MatrixException("Matrix is not square");
        }
        if (sign.length != 1) {
            throw new MatrixException("Sign array must have length one");
        }

        int i;
        int imax;
        int j;
        int k;
        double big;
        double dum;
        double sum;
        double temp;
        double[] scaling = new double[jDim];
        GeneralMatrix decomposition = new GeneralMatrix(this);

        sign[0] = 1.0;
        for (i = 0; i < iDim; i++) {
            big = 0.0;
            for (j = 0; j < jDim; j++) {
                temp = Math.abs(decomposition.values[i][j]);
                if (temp > big) {
                    big = temp;
                }
            }
            if (big == 0.0) {
                throw new MatrixException("Matrix is singular");
            }
            scaling[i] = 1.0 / big;
        }

        for (j = 0; j < jDim; j++) {
            for (i = 0; i < j; i++) {
                sum = decomposition.values[i][j];
                for (k = 0; k < i; k++) {
                    sum -= decomposition.values[i][k] * decomposition.values[k][j];
                }
                decomposition.values[i][j] = sum;
            }

            big = 0.0;
            imax = j;
            for (i = j; i < iDim; i++) {
                sum = decomposition.values[i][j];
                for (k = 0; k < j; k++) {
                    sum -= decomposition.values[i][k] * decomposition.values[k][j];
                }
                decomposition.values[i][j] = sum;
                dum = scaling[i] * Math.abs(sum);
                if (dum >= big) {
                    big = dum;
                    imax = i;
                }
            }

            if (decomposition.values[imax][j] == 0.0) {
                throw new MatrixException("Matrix is singular");
            }
            if (j != imax) {
                double[] row = decomposition.values[imax];
                decomposition.values[imax] = decomposition.values[j];
                decomposition.values[j] = row;
                sign[0] = -sign[0];
                scaling[imax] = scaling[j];
            }
            if (j != jDim - 1) {
                dum = 1.0 / decomposition.values[j][j];
                for (i = j + 1; i < iDim; i++) {
                    decomposition.values[i][j] *= dum;
                }
            }
        }
        return decomposition;
    }

    private void checkIndex(int i, int j) {
        if (i < 0 || j < 0 || i >= iDim || j >= jDim) {
            throw new MatrixException("Matrix index is out of bounds");
        }
    }
}
