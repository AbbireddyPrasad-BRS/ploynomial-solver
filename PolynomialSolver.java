import java.io.*;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.*;

public class PolynomialSolver {

    static class Root {
        int x;
        BigInteger y;
        Root(int x, BigInteger y) { this.x = x; this.y = y; }
    }

    public static void main(String[] args) throws Exception {
        if (args.length == 0) {
            System.out.println("Usage: java PolynomialSolver <input-json-file>");
            return;
        }

        String filename = args[0];
        String json = readFile(filename);

        // Parse the JSON manually (very basic, assumes format like your sample)
        Map<String, String> keys = parseKeys(json);
        int n = Integer.parseInt(keys.get("n"));
        int k = Integer.parseInt(keys.get("k"));
        int degree = k - 1;

        List<Root> roots = parseRoots(json);

        // Sort roots by x
        roots.sort(Comparator.comparingInt(r -> r.x));

        if (roots.size() < k) {
            System.out.println("Not enough roots to solve");
            return;
        }

        List<Root> selected = roots.subList(0, k);

        BigDecimal[][] A = new BigDecimal[k][k];
        BigDecimal[] Y = new BigDecimal[k];
        MathContext mc = new MathContext(100);

        for (int i = 0; i < k; i++) {
            Root r = selected.get(i);
            BigDecimal bdX = new BigDecimal(r.x);
            for (int j = 0; j < k; j++) {
                int power = degree - j;
                A[i][j] = (power == 0) ? BigDecimal.ONE : bdX.pow(power, mc);
            }
            Y[i] = new BigDecimal(r.y);
        }

        BigDecimal[] coeffs = gaussianElimination(A, Y, mc);

        // Print constant term a_0
        System.out.println(coeffs[k - 1].toBigInteger().toString());
    }

    static String readFile(String filename) throws IOException {
        BufferedReader br = new BufferedReader(new FileReader(filename));
        StringBuilder sb = new StringBuilder();
        String line;
        while((line = br.readLine()) != null) {
            sb.append(line.trim());
        }
        br.close();
        return sb.toString();
    }

    // Very basic JSON parser for keys { "n":..., "k":... }
    static Map<String,String> parseKeys(String json) {
        Map<String,String> map = new HashMap<>();
        String keysPart = json.substring(json.indexOf("\"keys\""), json.indexOf("}", json.indexOf("\"keys\"")) + 1);
        String[] parts = keysPart.split("[,:]");
        for (int i = 0; i < parts.length - 1; i++) {
            String key = parts[i].replaceAll("[\"{}\\[\\]]", "").trim();
            String val = parts[i+1].replaceAll("[\"{}\\[\\]]", "").trim();
            if (key.equals("n") || key.equals("k")) {
                map.put(key, val);
            }
        }
        return map;
    }

    // Parse all roots (keys except "keys") and decode y
    static List<Root> parseRoots(String json) {
    List<Root> roots = new ArrayList<>();
    // find all occurrences of "digit": { ... }
    int index = 0;
    while (true) {
        int keyStart = json.indexOf("\"", index);
        if (keyStart == -1) break;
        int keyEnd = json.indexOf("\"", keyStart + 1);
        if (keyEnd == -1) break;
        String keyStr = json.substring(keyStart + 1, keyEnd);
        if (keyStr.equals("keys")) {
            index = keyEnd + 1;
            continue;
        }
        int x;
        try {
            x = Integer.parseInt(keyStr);
        } catch (NumberFormatException e) {
            index = keyEnd + 1;
            continue;
        }
        // Find start of object
        int objStart = json.indexOf("{", keyEnd);
        int objEnd = json.indexOf("}", objStart);
        if (objStart == -1 || objEnd == -1) break;
        String objStr = json.substring(objStart, objEnd + 1);
        // Extract base
        String base = extractJsonValue(objStr, "base");
        String value = extractJsonValue(objStr, "value");

        if (base == null || value == null || base.isEmpty() || value.isEmpty()) {
            // System.out.println("Skipping root at x=" + x + " due to missing base or value");
            index = objEnd + 1;
            continue;
        }

        // System.out.println("x = " + x + ", base = " + base + ", value = " + value);

        BigInteger y = decodeBase(value, Integer.parseInt(base));
        roots.add(new Root(x, y));

        index = objEnd + 1;
    }
    return roots;
}


    static String extractJsonValue(String json, String key) {
        int idx = json.indexOf("\"" + key + "\"");
        if (idx < 0) return null;
        int colon = json.indexOf(":", idx);
        int comma = json.indexOf(",", colon);
        int end = comma > 0 ? comma : json.indexOf("}", colon);
        String val = json.substring(colon+1, end).replaceAll("[\"{}\\[\\]]", "").trim();
        return val;
    }

    static BigInteger decodeBase(String val, int base) {
        boolean negative = false;
        if (val.startsWith("-")) {
            negative = true;
            val = val.substring(1);
        }
        BigInteger bi = new BigInteger(val, base);
        return negative ? bi.negate() : bi;
    }

    static BigDecimal[] gaussianElimination(BigDecimal[][] A, BigDecimal[] Y, MathContext mc) {
        int n = Y.length;
        for (int i = 0; i < n; i++) {
            int max = i;
            for (int r = i + 1; r < n; r++) {
                if (A[r][i].abs().compareTo(A[max][i].abs()) > 0) max = r;
            }
            if (max != i) {
                BigDecimal[] tmpRow = A[i]; A[i] = A[max]; A[max] = tmpRow;
                BigDecimal tmpVal = Y[i]; Y[i] = Y[max]; Y[max] = tmpVal;
            }

            BigDecimal pivot = A[i][i];
            if (pivot.compareTo(BigDecimal.ZERO) == 0) throw new RuntimeException("Singular matrix");

            for (int j = i; j < n; j++) A[i][j] = A[i][j].divide(pivot, mc);
            Y[i] = Y[i].divide(pivot, mc);

            for (int r = 0; r < n; r++) {
                if (r == i) continue;
                BigDecimal factor = A[r][i];
                for (int c = i; c < n; c++) {
                    A[r][c] = A[r][c].subtract(factor.multiply(A[i][c], mc), mc);
                }
                Y[r] = Y[r].subtract(factor.multiply(Y[i], mc), mc);
            }
        }
        return Y;
    }
}
