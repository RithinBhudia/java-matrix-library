import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/** Compares determinant variances for random dense and tridiagonal matrices. */
public class DeterminantExperiment {
    public static double determinantVariance(Matrix matrix, int samples) {
        if (samples < 2) {
            throw new MatrixException("At least two samples are required");
        }

        double mean = 0.0;
        double sumOfSquaredDifferences = 0.0;
        for (int sample = 1; sample <= samples; sample++) {
            matrix.random();
            double determinant = matrix.determinant();
            double difference = determinant - mean;
            mean += difference / sample;
            sumOfSquaredDifferences += difference * (determinant - mean);
        }
        return sumOfSquaredDifferences / samples;
    }

    public static void main(String[] args) throws IOException {
        int maximumSize = args.length > 0 ? Integer.parseInt(args[0]) : 10;
        int samples = args.length > 1 ? Integer.parseInt(args[1]) : 10000;
        Path output = args.length > 2
                ? Path.of(args[2])
                : Path.of("results", "determinant-variance.csv");

        if (maximumSize < 2) {
            throw new MatrixException("Maximum size must be at least two");
        }
        Files.createDirectories(output.toAbsolutePath().getParent());

        StringBuilder results = new StringBuilder("size,general_variance,tridiagonal_variance\n");
        for (int size = 2; size <= maximumSize; size++) {
            double generalVariance = determinantVariance(new GeneralMatrix(size, size), samples);
            double tridiagonalVariance = determinantVariance(new TriMatrix(size), samples);
            results.append(size).append(',')
                    .append(generalVariance).append(',')
                    .append(tridiagonalVariance).append('\n');
        }
        Files.writeString(output, results.toString());
        System.out.println("Wrote " + output);
    }
}
