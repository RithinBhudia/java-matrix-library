/** Common operations for the matrix implementations in this project. */
public abstract class Matrix {
    protected int iDim;
    protected int jDim;

    protected Matrix(int firstDim, int secondDim) {
        iDim = firstDim;
        jDim = secondDim;
    }

    public String toString() {
        StringBuilder result = new StringBuilder();
        for (int i = 0; i < iDim; i++) {
            for (int j = 0; j < jDim; j++) {
                result.append(String.format("%-10.2f", getIJ(i, j)));
            }
            result.append(System.lineSeparator());
        }
        return result.toString();
    }

    public abstract double getIJ(int i, int j);

    public abstract void setIJ(int i, int j, double value);

    public abstract double determinant();

    public abstract Matrix add(Matrix second);

    public abstract Matrix multiply(Matrix matrix);

    public abstract Matrix multiply(double scalar);

    public abstract void random();
}
