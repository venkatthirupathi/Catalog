import org.json.*;
import java.nio.file.*;
import java.util.*;

public class PolynomialSecret {
    // Converts a number string from the given base to long
    public static long decodeBase(String value, int base) {
        return Long.parseLong(value, base);
    }

    // Gaussian elimination on (square) matrix to solve for coefficients
    // Returns coefficients in order: c0, c1, ..., c{k-1}
    public static double[] gaussianElimination(double[][] A, double[] b) {
        int n = b.length;
        for (int i = 0; i < n; i++) {
            // Find pivot
            int max = i;
            for (int j = i+1; j < n; j++) {
                if (Math.abs(A[j][i]) > Math.abs(A[max][i])) max = j;
            }
            // Swap rows
            double[] temp = A[i]; A[i] = A[max]; A[max] = temp;
            double tmpb = b[i]; b[i] = b[max]; b[max] = tmpb;
            // Eliminate
            for (int j = i+1; j < n; j++) {
                double f = A[j][i] / A[i][i];
                b[j] -= f * b[i];
                for (int k = i; k < n; k++) A[j][k] -= f * A[i][k];
            }
        }
        // Back substitute
        double[] x = new double[n];
        for (int i = n-1; i >= 0; --i) {
            x[i] = b[i];
            for (int j = i+1; j < n; ++j) x[i] -= A[i][j]*x[j];
            x[i] /= A[i][i];
        }
        return x;
    }

    public static void main(String[] args) throws Exception {
        // Read JSON input file (assume it's called "input.json" in working dir)
        String content = new String(Files.readAllBytes(Paths.get("input.json")));
        JSONObject root = new JSONObject(content);

        int n = root.getJSONObject("keys").getInt("n");
        int k = root.getJSONObject("keys").getInt("k");

        // Read roots and decoded values
        List<Integer> xArr = new ArrayList<>();
        List<Long> yArr = new ArrayList<>();

        // Find all numeric keys
        for (String key : root.keySet()) {
            if (key.equals("keys")) continue;
            int x = Integer.parseInt(key);
            JSONObject obj = root.getJSONObject(key);
            int base = Integer.parseInt(obj.getString("base"));
            String value = obj.getString("value");
            long y = decodeBase(value, base);
            xArr.add(x);
            yArr.add(y);
        }

        // Sort by x (just in case)
        ArrayList<Integer> indices = new ArrayList<>();
        for (int i=0; i< xArr.size(); ++i) indices.add(i);
        indices.sort(Comparator.comparingInt(xArr::get));

        // Only use first k roots
        double[][] A = new double[k][k];
        double[] b = new double[k];

        for (int i=0; i<k; ++i) {
            int idx = indices.get(i);
            int xi = xArr.get(idx);
            long yi = yArr.get(idx);
            b[i] = yi;
            double val = 1;
            for (int j = 0; j < k; ++j) {
                A[i][j] = val;
                val *= xi;
            }
        }

        double[] coeffs = gaussianElimination(A, b);

        System.out.println("Secret (constant term): " + Math.round(coeffs[0]));
    }
}
