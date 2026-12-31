import roc.rocnative.RocNative;
import java.nio.file.*; import java.util.*; import java.lang.reflect.*;
public class Kit {
  static double[] read(String f) throws Exception { List<String> l = Files.readAllLines(Paths.get(f)); double[] x = new double[l.size()]; for (int i = 0; i < x.length; i++) x[i] = Double.parseDouble(l.get(i).trim()); return x; }
  static Object call(RocNative r, String name, Object... args) throws Exception {
    for (Method m : RocNative.class.getDeclaredMethods()) if (m.getName().equals(name)) { m.setAccessible(true); return m.invoke(r, args); }
    throw new RuntimeException(name);
  }
  public static void main(String[] a) throws Exception {
    double[] neg = read(a[0]), pos = read(a[1]);
    RocNative r = new RocNative();
    for (String model : new String[]{"LabROC", "PropROC"}) {
      double[][] o = new double[7][1];
      call(r, "rocCategorizeAnd" + model, a.length > 6 ? Integer.parseInt(a[6]) : 1, neg.length, pos.length, neg, pos, 400, o[0], o[1], o[2], o[3], o[4], o[5], o[6]);
      String s = model.equals("LabROC") ? "Labroc" : "Proproc";
      System.out.printf("%s p1 %.5f p2 %.5f auc %.5f var.auc %.7f v11 %.6f v12 %.6f v22 %.6f%n", model, o[0][0], o[1][0], o[2][0], o[3][0], o[4][0], o[5][0], o[6][0]);
      double[] out = new double[1]; int[] err = new int[1];
      for (int flag = 0; flag <= 1; flag++) {
        double lo = flag == 1 ? (a.length > 2 ? Double.parseDouble(a[2]) : 0.0) : (a.length > 4 ? Double.parseDouble(a[4]) : 0.8), hi = flag == 1 ? (a.length > 3 ? Double.parseDouble(a[3]) : 0.2) : (a.length > 5 ? Double.parseDouble(a[5]) : 1.0);
        out[0] = Double.NaN; err[0] = -99; call(r, "rocPartialAuc" + s, o[0][0], o[1][0], lo, hi, flag, out, err);
        double pa = out[0]; int e1 = err[0]; out[0] = Double.NaN; err[0] = -99;
        call(r, "rocVarPartialAuc" + s, o[0][0], o[1][0], lo, hi, flag, o[4][0], o[6][0], o[5][0], out, err);
        System.out.printf("%s pauc.%s %.6f var.pauc.%s %.8f err %d %d%n", model, flag == 1 ? "fpf" : "tpf", pa, flag == 1 ? "fpf" : "tpf", out[0], e1, err[0]);
      }
      for (double f : new double[]{0.05, 0.1, 0.2, 0.5}) {
        out[0] = Double.NaN; call(r, "rocFpfFindTpf" + s, o[0][0], o[1][0], f, out, err); double tpf = out[0];
        out[0] = Double.NaN; call(r, "rocVarFpfFindTpf" + s, o[0][0], o[1][0], o[4][0], o[6][0], o[5][0], f, out, err); double v = out[0];
        out[0] = Double.NaN; call(r, "rocTpfFindFpf" + s, o[0][0], o[1][0], 1 - f, out, err); double fpf = out[0];
        out[0] = Double.NaN; call(r, "rocVarTpfFindFpf" + s, o[0][0], o[1][0], o[4][0], o[6][0], o[5][0], 1 - f, out, err);
        System.out.printf("%s at %.2f tpf %.6f var.tpf %.8f fpf.at.tpf %.6f var.fpf %.8f%n", model, f, tpf, v, fpf, out[0]);
      }
    }
  }
}
