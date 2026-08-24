public class MatrixTests {
    private static final double TOLERANCE = 1.0e-10;

    public static void main(String[] args) {
        testConstructionAndAccess();
        testInvalidIndices();
        testAdditionAndScalarMultiplication();
        testMatrixMultiplication();
        testDeterminantsAndSingularMatrices();
        testLUDecomposition();
        testCopyConstructors();
        System.out.println("All matrix tests passed.");
    }

    private static void testConstructionAndAccess() {
        GeneralMatrix general = new GeneralMatrix(2, 3);
        general.setIJ(1, 2, 7.5);
        equals(7.5, general.getIJ(1, 2), "dense get/set");

        TriMatrix tri = new TriMatrix(3);
        tri.setIJ(0, 1, 2.0);
        tri.setIJ(1, 1, 3.0);
        tri.setIJ(2, 1, 4.0);
        equals(2.0, tri.getIJ(0, 1), "upper diagonal");
        equals(3.0, tri.getIJ(1, 1), "main diagonal");
        equals(4.0, tri.getIJ(2, 1), "lower diagonal");
        equals(0.0, tri.getIJ(0, 2), "implicit zero");
    }

    private static void testInvalidIndices() {
        expectException(() -> new GeneralMatrix(0, 1));
        expectException(() -> new TriMatrix(0));
        expectException(() -> new GeneralMatrix(2, 2).getIJ(2, 0));
        expectException(() -> new TriMatrix(2).setIJ(0, 1 + 1, 1.0));
        expectException(() -> new TriMatrix(3).setIJ(0, 2, 1.0));
    }

    private static void testAdditionAndScalarMultiplication() {
        TriMatrix first = tri2By2(1, 2, 3, 4);
        TriMatrix second = tri2By2(5, 6, 7, 8);
        Matrix sum = first.add(second);
        equals(6.0, sum.getIJ(0, 0), "addition");
        equals(12.0, sum.getIJ(1, 1), "addition");
        expectException(() -> first.add(new GeneralMatrix(3, 3)));

        Matrix scaled = first.multiply(2.0);
        equals(2.0, scaled.getIJ(0, 0), "tridiagonal scalar multiplication");
        equals(6.0, scaled.getIJ(1, 0), "tridiagonal scalar multiplication");
    }

    private static void testMatrixMultiplication() {
        GeneralMatrix left = new GeneralMatrix(2, 3);
        GeneralMatrix right = new GeneralMatrix(3, 2);
        double[][] leftValues = {{1, 2, 3}, {4, 5, 6}};
        double[][] rightValues = {{7, 8}, {9, 10}, {11, 12}};
        fill(left, leftValues);
        fill(right, rightValues);
        Matrix product = left.multiply(right);
        equals(58.0, product.getIJ(0, 0), "dense product");
        equals(154.0, product.getIJ(1, 1), "dense product");

        GeneralMatrix rightTwoByTwo = new GeneralMatrix(2, 2);
        fill(rightTwoByTwo, new double[][] {{7, 8}, {9, 10}});
        Matrix triProduct = tri2By2(1, 2, 3, 4).multiply(rightTwoByTwo);
        equals(25.0, triProduct.getIJ(0, 0), "tridiagonal product");
        expectException(() -> left.multiply(new GeneralMatrix(2, 2)));
    }

    private static void testDeterminantsAndSingularMatrices() {
        GeneralMatrix general = new GeneralMatrix(3, 3);
        fill(general, new double[][] {{2, 1, 3}, {0, 1, 4}, {5, 2, 0}});
        equals(-11.0, general.determinant(), "dense determinant");
        equals(-2.0, tri2By2(1, 2, 3, 4).determinant(), "tridiagonal determinant");
        equals(-1.0, tri2By2(0, 1, 1, 0).determinant(), "zero-pivot tridiagonal determinant");

        GeneralMatrix singular = new GeneralMatrix(2, 2);
        fill(singular, new double[][] {{1, 2}, {2, 4}});
        expectException(singular::determinant);
        expectException(() -> tri2By2(1, 2, 2, 4).determinant());
    }

    private static void testLUDecomposition() {
        GeneralMatrix general = new GeneralMatrix(2, 2);
        fill(general, new double[][] {{0, 1}, {2, 3}});
        double[] sign = new double[1];
        GeneralMatrix packed = general.LUdecomp(sign);
        equals(-1.0, sign[0], "dense LU pivot sign");
        equals(2.0, packed.getIJ(0, 0), "dense LU pivot");

        TriMatrix tri = new TriMatrix(3);
        fill(tri, new double[][] {{2, 1, 0}, {3, 4, 1}, {0, 5, 6}});
        TriMatrix packedTri = tri.LUdecomp();
        equals(1.5, packedTri.getIJ(1, 0), "tridiagonal L multiplier");
        equals(2.5, packedTri.getIJ(1, 1), "tridiagonal U diagonal");
        equals(4.0, packedTri.getIJ(2, 2), "tridiagonal U diagonal");
    }

    private static void testCopyConstructors() {
        GeneralMatrix general = new GeneralMatrix(2, 2);
        general.setIJ(0, 0, 1.0);
        GeneralMatrix copy = new GeneralMatrix(general);
        general.setIJ(0, 0, 9.0);
        equals(1.0, copy.getIJ(0, 0), "dense copy");

        TriMatrix tri = tri2By2(1, 2, 3, 4);
        TriMatrix triCopy = new TriMatrix(tri);
        tri.setIJ(0, 0, 9.0);
        equals(1.0, triCopy.getIJ(0, 0), "tridiagonal copy");
    }

    private static TriMatrix tri2By2(double a, double b, double c, double d) {
        TriMatrix matrix = new TriMatrix(2);
        matrix.setIJ(0, 0, a);
        matrix.setIJ(0, 1, b);
        matrix.setIJ(1, 0, c);
        matrix.setIJ(1, 1, d);
        return matrix;
    }

    private static void fill(Matrix matrix, double[][] values) {
        for (int i = 0; i < values.length; i++) {
            for (int j = 0; j < values[i].length; j++) {
                if (values[i][j] != 0.0 || Math.abs(i - j) <= 1) {
                    matrix.setIJ(i, j, values[i][j]);
                }
            }
        }
    }

    private static void equals(double expected, double actual, String description) {
        if (Math.abs(expected - actual) > TOLERANCE) {
            throw new AssertionError(description + ": expected " + expected + ", got " + actual);
        }
    }

    private static void expectException(Runnable operation) {
        try {
            operation.run();
            throw new AssertionError("Expected MatrixException");
        } catch (MatrixException expected) {
            // Expected outcome.
        }
    }
}
