import roc.rocnative.RocNative; import java.lang.reflect.*;
public class CIgrid {
  public static void main(String[] a) throws Exception {
    RocNative r = new RocNative(); Method me = null;
    for (Method m : RocNative.class.getDeclaredMethods()) if (m.getName().equals("rocNonParametricExactCIEmpiricalFPF")) { m.setAccessible(true); me = m; }
    int N = Integer.parseInt(a[0]);
    for (int n = 1; n <= N; n++) for (int k = 0; k <= n; k++) { double[] lo = {-9}, hi = {-9}; int[] err = {-9}; me.invoke(r, n, k, 0.95, 0, lo, hi, err); System.out.printf("%d %d %.8f %.8f %d%n", n, k, lo[0], hi[0], err[0]); }
  }
}
