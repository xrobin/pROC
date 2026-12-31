import roc.rocnative.RocNative;
import java.nio.file.*; import java.util.*; import java.lang.reflect.*;
public class NP {
  // file: one case per line, "x y" with NA for missing
  static double[][] read(String f) throws Exception { List<String> l = Files.readAllLines(Paths.get(f)); double[][] x = new double[l.size()][]; for (int i = 0; i < x.length; i++) { String[] p = l.get(i).trim().split("\\s+"); x[i] = new double[p.length]; for (int j = 0; j < p.length; j++) x[i][j] = p[j].equals("NA") ? Double.NaN : Double.parseDouble(p[j]); } return x; }
  static Object call(RocNative r, String name, Object... args) throws Exception {
    for (Method m : RocNative.class.getDeclaredMethods()) if (m.getName().equals(name)) { m.setAccessible(true); return m.invoke(r, args); }
    throw new RuntimeException(name);
  }
  public static void main(String[] a) throws Exception {
    double[][] neg = read(a[0]), pos = read(a[1]); int T = neg[0].length; boolean colMajor = a[2].equals("col");
    double[] vn = new double[neg.length * T], vp = new double[pos.length * T]; int[] dn = new int[neg.length * T], dp = new int[pos.length * T];
    for (int i = 0; i < neg.length; i++) for (int t = 0; t < T; t++) { int k = colMajor ? i + neg.length * t : t + T * i; boolean miss = Double.isNaN(neg[i][t]); vn[k] = miss ? 0 : neg[i][t]; dn[k] = miss ? 0 : 1; }
    for (int i = 0; i < pos.length; i++) for (int t = 0; t < T; t++) { int k = colMajor ? i + pos.length * t : t + T * i; boolean miss = Double.isNaN(pos[i][t]); vp[k] = miss ? 0 : pos[i][t]; dp[k] = miss ? 0 : 1; }
    RocNative r = new RocNative();
    for (String m : new String[]{"rocGallas", "rocZhouAndGatsonis"}) {
      double[] o1 = new double[16], o2 = new double[64]; Arrays.fill(o1, -9); Arrays.fill(o2, -9);
      call(r, m, neg.length, pos.length, T, vn, vp, dn, dp, o1, o2);
      System.out.println(m + " out1 " + Arrays.toString(Arrays.copyOf(o1, 4)) + " out2 " + Arrays.toString(Arrays.copyOf(o2, 6)));
    }
  }
}
