// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
package io.github.rootcoder007.crimlab;

/** The tests, with no test framework: java ... Tests; exit status 1 on a failure. */
public final class Tests {
  private Tests() {}

  private static int bad = 0;

  private static void ck(String what, boolean ok) {
    if (!ok) {
      bad++;
      System.out.println("FAIL " + what);
    }
  }

  private static String err(String f, String a) {
    try {
      Crimlab.jrun(f, a);
      return "";
    } catch (IllegalArgumentException e) {
      return e.getMessage();
    }
  }

  private static final String ABC =
      "{\"obs\": 0.8, \"sim0\": {\"call\": \"s0\"}, \"sim1\": {\"call\": \"s1\"}, \"n\": 400,"
          + " \"tol\": 0.15, \"seed\": 3}";

  // n summaries, each v
  private static Crimlab.Func fixed(double v) {
    return a -> {
      int n = Integer.parseInt(a.replaceAll("[\\[\\]]", "").trim());
      StringBuilder b = new StringBuilder("[");
      for (int i = 0; i < n; i++) {
        b.append(i == 0 ? "" : ",").append(v);
      }
      return b.append("]").toString();
    };
  }

  private static String h0(String r) {
    return r.substring(r.indexOf("\"n\":{\"h0\":") + 10).split(",")[0];
  }

  private static void callbacks() {
    String r = Crimlab.jrunf("abcbf", ABC, java.util.Map.of("s0", fixed(0.9), "s1", fixed(0.5)));
    String n0 = h0(r);
    ck("callback accepted " + r, r.contains("\"acc\":{\"h0\":" + n0 + ",\"h1\":0}"));
    String b =
        Crimlab.jrun(
            "abcbf",
            "{\"obs\": 0.8, \"sim0\": {\"norm\": {\"mean\": 1}}, \"sim1\": {\"norm\": {}}, \"n\": 400,"
                + " \"tol\": 0.15, \"seed\": 3}");
    ck("callback propositions " + b, h0(b).equals(n0));
    Crimlab.Func boom = a -> {
      throw new ArithmeticException("the simulator broke");
    };
    try {
      Crimlab.jrunf("abcbf", ABC, java.util.Map.of("s0", boom, "s1", fixed(0)));
      ck("callback error", false);
    } catch (IllegalArgumentException e) {
      ck("callback error " + e.getMessage(),
          e.getMessage().contains("`sim0(n)` failed") && e.getCause() instanceof ArithmeticException);
    }
    Crimlab.Func stop = a -> {
      throw new Crimlab.Stop("enough");
    };
    try {
      Crimlab.jrunf("abcbf", ABC, java.util.Map.of("s0", stop, "s1", fixed(0)));
      ck("callback stop", false);
    } catch (Crimlab.Stop e) {
      ck("callback stop", e.getMessage().equals("enough"));
    }
    int[] k = {0};
    Crimlab.Func fit = a -> {
      if (++k[0] % 3 == 0) {
        throw new IllegalStateException("no fit");
      }
      return "0";
    };
    r = Crimlab.jrunf("optbs",
        "{\"fit\": {\"call\": \"f\"}, \"perf\": {\"call\": \"p\"}, \"data\": {\"i\": [1, 2, 3]},"
            + " \"nboot\": 9, \"seed\": 1}",
        java.util.Map.of("f", fit, "p", a -> "1"));
    ck("callback optbs " + r, r.contains("\"nok\":6"));
    // threads: each call has its own functions
    java.util.List<Thread> ts = new java.util.ArrayList<>();
    String[] got = new String[8];
    for (int i = 0; i < got.length; i++) {
      final int j = i;
      Thread t = new Thread(() -> got[j] =
          Crimlab.jrunf("abcbf", ABC, java.util.Map.of("s0", fixed(0.9), "s1", fixed(0.5))));
      ts.add(t);
      t.start();
    }
    for (Thread t : ts) {
      try {
        t.join();
      } catch (InterruptedException e) {
        Thread.currentThread().interrupt();
      }
    }
    for (String g : got) {
      ck("callback threads", r.length() > 0 && g != null && g.equals(Crimlab.jrunf("abcbf", ABC,
          java.util.Map.of("s0", fixed(0.9), "s1", fixed(0.5)))));
    }
  }

  // Fns: the function by name, and its Javadoc, which carries the formulas
  // (in plain text) and the references of its R help page (dev/rdoc.R)
  private static void docs() {
    String a = "{\"day\": [40, 60], \"night\": [50, 50]}";
    ck("Fns.vodtst", Fns.vodtst(a).equals(Crimlab.jrun("vodtst", a)));
    java.nio.file.Path f = java.nio.file.Path.of("src/main/java/io/github/rootcoder007/crimlab/Fns.java");
    if (!java.nio.file.Files.isRegularFile(f)) {
      return;
    }
    String s;
    try {
      s = java.nio.file.Files.readString(f).replaceAll("\n\\s*\\* ?", " ").replaceAll("\\s+", " ");
    } catch (java.io.IOException e) {
      ck("Fns.java: " + e.getMessage(), false);
      return;
    }
    String[][] want = {
      {"vodtst", "ratio_g = (D_g / D_r) / (N_g / N_r)", "10.1198/016214506000000168"},
      {"tfrp", "prod_h (1 - L_h)", "10.1016/S1355-0306(98)72068-4"},
      {"bnet", "P(x_1, ..., x_V) = prod over v", "10.1111/j.2517-6161.1988.tb01721.x"},
      {"abcbf", "(A_0(t) / A_1(t))", "10.1145/42372.42381"},
    };
    for (String[] w : want) {
      int e = s.indexOf("public static String " + w[0] + "(");
      int b = s.lastIndexOf("/**", e);
      String d = e < 0 || b < 0 ? "" : s.substring(b, e);
      ck("Javadoc of " + w[0] + " holds " + w[1], d.contains(w[1]));
      ck("Javadoc of " + w[0] + " holds " + w[2], d.contains(w[2]));
    }
  }

  public static void main(String[] args) {
    String r = Crimlab.jrun("losbnd", "{\"done\": [30, 45, 60, 90, 120], \"open\": [100, 150, 200]}");
    ck("losbnd " + r, r.equals("{\"mean\":69,\"age\":150,\"lower\":99.375,\"bias\":30.375}"));
    r = Crimlab.jrun("sntbnd", "{\"y\": [1, 0, 1, 1, 0, 0], \"z\": [\"a\", \"a\", \"b\", \"b\", \"b\", \"a\"], \"treat\": \"b\"}");
    ck("sntbnd " + r, r.startsWith("{\"term\":[\"a\",\"b\",\"effect\"],\"share\":[0.5,0.5,null]"));
    ck("selftest", Crimlab.jrun("selftest", "{}").contains("\"nfail\":0,\"report\":\"\""));
    ck("jfns", Crimlab.jfns().contains("\"kinidx\":[\"g1\",\"g2\",\"freq\",\"rel?\",\"theta?\"]"));
    ck("refused", err("orrisk", "{\"or\": 2, \"rate\": 1, \"share\": 0.3}")
        .equals("orrisk: `rate` must be one number strictly between 0 and 1."));
    ck("count past int", err("erltr", "{\"lam\":[7,6,6,6],\"mu\":1,\"c\":7,\"days\":1e78}")
        .equals("erltr: `days` must be between 1 and 2147483647."));
    ck("grid past int", err("erlmap", "{\"lbar\":6,\"ra\":0.5,\"mu\":1,\"tgt\":0.2,\"np\":1e78}")
        .equals("erlmap: `np` must be between 2 and 2147483647."));
    ck("no function", err("nope", "{}").contains("no function nope"));
    r = Crimlab.jrun("ntdeg", "{\"from\": [\"a\", \"a\"], \"to\": [\"b\", \"c\"]}");
    ck("ntdeg " + r, r.startsWith("{\"node\":[\"a\",\"b\",\"c\"],\"deg\":[2,1,1]"));
    for (String f : new String[] {"cgstat", "bdig", "txcal", "crsev", "cconc", "clrilr", "lgtreg", "jpipe", "evlx",
        "cntreg", "calaud", "jmono", "mndla", "yoypx", "lostay", "hwkfit", "didfe", "svymx", "wcbx", "dmlx", "knxnr"}) {
      ck(f, err(f, "{}").endsWith("is missing."));
    }
    StringBuilder b = new StringBuilder("{\"same\": [");
    for (int i = 1; i < 20000; i++) {
      b.append(i == 1 ? "" : ",").append(i / 7.0);
    }
    String v = b.substring(b.indexOf("[") + 1);
    r = Crimlab.jrun("lrcal", b + "], \"diff\": [" + v + "]}");
    ck("large result", r.length() > 1 << 16);
    callbacks();
    try {
      bad += WebTests.run();
    } catch (java.io.IOException e) {
      ck("the network clients: " + e, false);
    }
    docs();
    System.out.println("Tests: " + (bad == 0 ? "all passed" : bad + " failed"));
    if (bad != 0) {
      System.exit(1);
    }
  }
}
