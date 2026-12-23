/* Lance Bachmeier
 * May 9, 2025
 * 
 * This module wraps the arima functionality in base R.
 * The goal is to add ARIMA functionality to D and then move on to other
 * things without going down rabbit holes. */
import betterr.everything;
import betterr.rdata;
import std.conv;

struct ArimaFit(long f) {
  List fit;
  long p;
  long q;
  
  /* Migration step 4: constructors take the series object directly
   * (RData) instead of interpolating its bound name into a command
   * string. */
  this(RData x, long[2] order) {
    this(x, order[0], order[1]);
  }
  
  this(RData x, long _p, long _q) {
    fit = List(callR("arima", [arg("", x),
      arg("order", rawCode("c(" ~ _p.to!string ~ ", 0, " ~ _q.to!string ~ ")"))]));
    p = _p;
    q = _q;
  }
  
  Vector coef() {
    return Vector(callR("$", [arg("", fit), arg("", "coef")]));
  }
  
  TS!f pred(long h=1) {
    auto pr = callR("predict", [arg("", fit), arg("", cast(double) h)]);
    return TS!f(callR("$", [arg("", pr), arg("", "pred")]));
  }
}

/* Signatures use RegularTS!f/AnnualTS directly rather than the TS
 * alias: a template parameter cannot be inferred through an alias
 * template, so arima(ts, 1, 1) without an explicit !f never compiled
 * (pre-existing breakage, fixed during the migration). TS!f is the
 * same type, so the API is unchanged. */
ArimaFit!f arima(long f)(RegularTS!f x, long[2] order) {
  return ArimaFit!f(x.data, order);
}

ArimaFit!f arima(long f)(RegularTS!f x, long p, long q) {
  return ArimaFit!f(x.data, p, q);
}

ArimaFit!1 arima(AnnualTS x, long[2] order) {
  return ArimaFit!1(x.data, order);
}

ArimaFit!1 arima(AnnualTS x, long p, long q) {
  return ArimaFit!1(x.data, p, q);
}
