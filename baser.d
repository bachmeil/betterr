module betterr.baser;

import betterr.list, betterr.rdata, betterr.vector;
import betterr.r;
import std.array, std.conv, std.string;

/* Note: This file is harder to read because of the use of mixins.
 * This was the best way to handle it - better than duplicating functions
 * and better than templates. */

/* Function takes one argument, but requires different treatment
 * for Vector, double, int, and long arguments. Returns the same
 * type as the argument. */
string function0(string name, string rname) {
  return `double NAME(double x) {
  return evalR("RNAME(" ~ x.to!string ~ ")").scalar;
}

int NAME(int x) {
  return evalR("RNAME(" ~ x.to!string ~ "L)").scalar!int;
}

long NAME(long x) {
  return evalR("RNAME(" ~ x.to!string ~ "L)").scalar!long;
}

Vector NAME(Vector v) {
  return Vector("RNAME(" ~ v.name ~ ")");
}

Vector NAME(double[] arr) {
  auto v = Vector(arr);
  return Vector("RNAME(" ~ v.name ~ ")");
}
`.replace("RNAME", rname).replace("NAME", name);
}

string function0(string name) {
  return function0(name, name);
}

string function1(string name, string rname) {
  return `double ` ~ name ~ `(RData obj, bool removeNA=false) {
  if (removeNA) {
    return evalR("` ~ rname ~ `(" ~ obj.name ~ ", na.rm=TRUE)").scalar;
  } else {
    return evalR("` ~ rname ~ `(" ~ obj.name ~ ")").scalar;
  }
}
`;
}

string function1(string name) {
  return function1(name, name);
}

/* This function type takes double, long, and Vector arguments,
 * returning a double in the first two cases, and a Vector in the last.
 * There are no optional arguments. */
string function2(string name, string rname) {
  return `
double NAME(double x) {
  return evalR("RNAME(" ~ x.to!string ~ ")").scalar!double;
}

double NAME(long x) {
  return evalR("RNAME(" ~ x.to!string ~ ")").scalar!double;
}

Vector NAME(Vector v) {
  return Vector("RNAME(" ~ v.name ~ ")");
}

Vector NAME(double[] arr) {
  auto v = Vector(arr);
  return Vector("RNAME(" ~ v.name ~ ")");
}
`.replace("RNAME", rname).replace("NAME", name);
}

string function2(string name) {
  return function2(name, name);
}

/* This function type takes a Vector as an argument. It returns a
 * Vector. There are no optional arguments. */
string function3(string name, string rname) {
  return `
Vector NAME(Vector v) {
  return Vector("RNAME(" ~ v.name ~ ")");
}

Vector NAME(double[] arr) {
  auto v = Vector(arr);
  return Vector("RNAME(" ~ v.name ~ ")");
}
`.replace("RNAME", rname).replace("NAME", name);
}

string function3(string name) {
  return function3(name, name);
}

/* This function type takes double, long, and Vector arguments,
 * returning a double in the first two cases, and a Vector in the last.
 * There are optional arguments with a default value. */
string function4(string name, string rname, string _default) {
  return `
double NAME(double x, string opt="OPTIONS") {
  return evalR("RNAME(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

double NAME(long x, string opt="OPTIONS") {
  return evalR("RNAME(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

Vector NAME(Vector v, string opt="OPTIONS") {
  return Vector("RNAME(" ~ v.name ~ ", " ~ opt ~ ")");
}

Vector NAME(double[] arr, string opt="OPTIONS") {
  auto v = Vector(arr);
  return Vector("RNAME(" ~ v.name ~ ", " ~ opt ~ ")");
}
`.replace("RNAME", rname).replace("NAME", name).replace("OPTIONS", _default);
}

/* This function type takes double, long, and Vector arguments,
 * returning a double in all cases. There are optional arguments with 
 * a default value. 
 * 
 * Obviously a lot of code duplication, but it's possible I'll change
 * this in the future, and this makes it easier to work with. It's not
 * a problem anyway since I'm using this to generate code. */
string function5(string name, string rname, string _default) {
  return `
double NAME(double x, string opt="OPTIONS") {
  return evalR("RNAME(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

double NAME(long x, string opt="OPTIONS") {
  return evalR("RNAME(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

double NAME(Vector v, string opt="OPTIONS") {
  return evalR("RNAME(" ~ v.name ~ ", " ~ opt ~ ")").scalar!double;
}

double NAME(double[] arr, string opt="OPTIONS") {
  auto v = Vector(arr);
  return evalR("RNAME(" ~ v.name ~ ", " ~ opt ~ ")").scalar!double;
}
`.replace("RNAME", rname).replace("NAME", name).replace("OPTIONS", _default);
}

/* This function type takes a Vector as an argument. It returns a
 * double. There are optional arguments. */
string function6(string name, string rname, string _default) {
  return `
double NAME(Vector v, string opt="OPTIONS") {
  return evalR("RNAME(" ~ v.name ~ ", " ~ opt ~ ")").scalar!double;
}

double NAME(double[] arr, string opt="OPTIONS") {
  auto v = Vector(arr);
  return evalR("RNAME(" ~ v.name ~ ", " ~ opt ~ ")").scalar!double;
}
`.replace("RNAME", rname).replace("NAME", name).replace("OPTIONS", _default);
}

/* This function type takes a Vector as an argument. It returns a
 * Vector. There are optional arguments. */
string function7(string name, string rname, string _default) {
  return `
Vector NAME(Vector v, string opt="OPTIONS") {
  return Vector("RNAME(" ~ v.name ~ ", " ~ opt ~ ")");
}

Vector NAME(double[] arr, string opt="OPTIONS") {
  auto v = Vector(arr);
  return Vector("RNAME(" ~ v.name ~ ", " ~ opt ~ ")");
}
`.replace("RNAME", rname).replace("NAME", name).replace("OPTIONS", _default);
}

/* ==========================================================================
 * Native D versions of abs, sqrt, ceiling, floor, trunc, round and signif.
 *
 * The mixin-generated versions of these functions built an R expression and
 * evaluated it with evalR on every call. The versions below compute in D:
 *
 * - The scalar overloads call the D standard library (std.math) and the C
 *   math library (core.stdc.math).
 * - The Vector and double[] overloads loop over the elements in D and only
 *   allocate the result vector on the R side, instead of parsing and
 *   evaluating an R expression. Note that Vector's constructor still
 *   allocates by evaluating "double(n)" in R, so one small evalR remains
 *   per call; allocating through the R API (Rf_allocVector) instead would
 *   remove it and is a possible follow-up.
 * - round and signif are ports of R's own compiled routines fround and fprec
 *   (src/nmath/fround.c and src/nmath/fprec.c in the R sources), so they
 *   reproduce R's results, including round-half-to-even. The C library
 *   functions they rely on (log10, logb, nearbyint, ...) are called through
 *   core.stdc.math, i.e. the same library R itself uses; std.math.log10 is
 *   a pure D implementation and can differ by 1 ulp.
 *
 * Missing values follow R's dispatchers in src/main/arithmetic.c. sqrt,
 * ceiling, floor and trunc go through R's math1 dispatcher: when the result
 * is NaN and the input was NaN the incoming value is kept unchanged, which
 * preserves R's NA_real_. abs follows R's do_abs, a plain fabs() loop with
 * no NaN handling. For round and signif (R's math2), an NA input gives NA
 * and any other NaN input gives NaN. Unlike R, no "NaNs produced" warning
 * is issued (e.g. for sqrt of a negative number).
 *
 * The int and long overloads preserve the behavior of the mixin versions,
 * which sent the value to R and coerced the result back with Rf_asInteger:
 * truncation toward zero, and NA_integer_ (int.min) for NaN or results
 * outside the 32-bit integer range (see asIntegerR). This keeps the old
 * quirks, e.g. sqrt(5) == 2 and long arguments whose result falls outside
 * the int range give int.min.
 * ========================================================================== */

static import std.math;

/* R's NA_real_ is a NaN whose low 32 bits hold 1954 (0x7A2); R's ISNA macro
 * tests exactly this (R_NaN_is_R_NA in src/main/arithmetic.c). */
private bool isNA(double x) {
  if (!std.math.isNaN(x)) return false;
  ulong bits = *cast(ulong*) &x;
  version (LittleEndian) {
    return (bits & 0xFFFF_FFFF) == 1954;
  } else {
    return (bits >> 32) == 1954;
  }
}

/* The canonical NA_real_ bit pattern R produces (R_ValueOfNA in
 * src/main/arithmetic.c): high word 0x7ff00000, low word 1954. */
private double naReal() {
  double na = void;
  *cast(ulong*) &na = 0x7FF0_0000_0000_07A2;
  return na;
}

/* Port of R's IntegerFromReal (src/main/coerce.c), which is what Rf_asInteger
 * does with a double: NaN and values outside the 32-bit integer range give
 * NA_INTEGER (int.min); anything else is truncated toward zero. */
private int asIntegerR(double x) {
  if (std.math.isNaN(x) || x >= 2147483648.0 || x <= -2147483648.0) {
    return int.min;
  }
  return cast(int) x;
}

/* R's math1 dispatcher (src/main/arithmetic.c): when f(x) is NaN and x was
 * NaN, the incoming value is kept as-is so that NA_real_ survives. */
private double preserveNaN(double x, double y) {
  return (std.math.isNaN(y) && std.math.isNaN(x)) ? x : y;
}

/* Port of R's R_pow_di (src/main/arithmetic.c): x^n for integer n by
 * exponentiation by squaring. fround and fprec use this instead of pow(),
 * and the results can differ by 1 ulp. */
private double rPowDi(double x, int n) {
  import core.stdc.math : pow;
  if (std.math.isNaN(x)) return x;
  double xn = 1.0;
  if (n != 0) {
    if (!std.math.isFinite(x)) return pow(x, cast(double) n);
    bool neg = n < 0;
    if (neg) n = -n;
    for (;;) {
      if (n & 1) xn *= x;
      n >>= 1;
      if (n) x *= x; else break;
    }
    if (neg) xn = 1.0 / xn;
  }
  return xn;
}

/* Port of R's fround (src/nmath/fround.c), the compiled routine behind
 * round(): x rounded to `digits` decimal digits, rounding half to even. */
private double froundR(double x, double digits) {
  import core.stdc.math : floor, ceil, nearbyint, logb;
  enum MAX_DIGITS = 308 + 15; // DBL_MAX_10_EXP + DBL_DIG
  enum max10e = 308;         // DBL_MAX_10_EXP
  enum DBL_DIG = 15;

  if (std.math.isNaN(x) || std.math.isNaN(digits)) return x + digits;
  if (!std.math.isFinite(x)) return x;

  if (digits > MAX_DIGITS || x == 0.0) {
    return x;
  } else if (digits < -max10e) { // includes -Inf
    return 0.0;
  } else if (digits == 0.0) {   // common case
    return nearbyint(x);
  }

  int dig = cast(int) floor(digits + 0.5);
  double sgn = 1.0;
  if (x < 0.0) {
    sgn = -1.0;
    x = -x;
  } // now x > 0
  double l10x = M_LOG10_2 * (0.5 + logb(x)); // ~= log10(x), but cheaper
  if (l10x + dig > DBL_DIG) {
    // rounding to so many digits that no rounding is needed
    return sgn * x;
  } else {
    double pow10, x10, i10, xd, xu; // xd/xu: x rounded down/up
    if (dig <= max10e) { // 10^dig and x * 10^dig do not overflow
      pow10 = rPowDi(10.0, dig);
      x10 = x * pow10;
      i10 = floor(x10);
      xd = i10 / pow10;
      xu = ceil(x10) / pow10;
    } else { // |x| << 1, around 1e-305
      int e10 = dig - max10e; // > 0
      double p10 = rPowDi(10.0, e10);
      pow10 = rPowDi(10.0, max10e);
      x10 = (x * pow10) * p10;
      i10 = floor(x10);
      xd = i10 / pow10 / p10;
      xu = ceil(x10) / pow10 / p10;
    }
    double du = xu - x;
    double dd = x - xd;
    // Round half to even: when x lies exactly halfway between xd and xu,
    // round up only when i10 is odd, so the retained digit becomes even.
    return sgn * ((du < dd || (i10 % 2.0 == 1.0 && du == dd)) ? xu : xd);
  }
}

/* Port of R's fprec (src/nmath/fprec.c), the compiled routine behind
 * signif(): x rounded to `digits` significant decimal digits. */
private double fprecR(double x, double digits) {
  import core.stdc.math : floor, nearbyint, log10, round, fabs;
  enum MAX_DIGITS = 22;
  enum max10e = 308; // DBL_MAX_10_EXP

  if (std.math.isNaN(x) || std.math.isNaN(digits)) return x + digits;
  if (!std.math.isFinite(x)) return x;
  if (!std.math.isFinite(digits)) {
    if (digits > 0.0) return x;
    else digits = 1.0;
  }
  if (x == 0.0) return x;

  // C casts round(digits) to int; out-of-range values are undefined there
  // and produce INT_MIN on x86, which is then clamped to 1 below. R relies
  // on this (signif(123.456, 1e10) == 100), so reproduce it deliberately.
  double rd = round(digits);
  int dig = (rd >= 2147483648.0 || rd < -2147483648.0) ? int.min : cast(int) rd;
  if (dig > MAX_DIGITS) {
    return x;
  } else if (dig < 1) {
    dig = 1;
  }

  double sgn = 1.0;
  if (x < 0.0) {
    sgn = -sgn;
    x = -x;
  }
  double l10 = log10(x);
  int e10 = dig - 1 - cast(int) floor(l10);
  if (fabs(l10) < max10e - 2) {
    double p10 = 1.0;
    if (e10 > max10e) { // numbers less than 10^(dig-1) * 1e-308
      p10 = rPowDi(10.0, e10 - max10e);
      e10 = max10e;
    }
    double pow10;
    if (e10 > 0) { // try to keep pow10 >= 1 so it is exactly representable
      pow10 = rPowDi(10.0, e10);
      return sgn * (nearbyint((x * pow10) * p10) / pow10) / p10;
    } else {
      pow10 = rPowDi(10.0, -e10);
      return sgn * (nearbyint(x / pow10) * pow10);
    }
  } else { // large or small
    bool doRound = log10(double.max) - l10 >= rPowDi(10.0, -dig);
    int e2 = dig + (e10 > 0 ? 1 : -1) * MAX_DIGITS;
    double p10 = rPowDi(10.0, e2);
    double P10 = rPowDi(10.0, e10 - e2);
    x *= p10;
    x *= P10; // p10 * P10 == 10^e10
    if (doRound) x += 0.5;
    x = floor(x) / p10;
    return sgn * x / P10;
  }
}

/* R's math2 dispatcher (src/main/arithmetic.c) as applied to round and
 * signif: an NA in either argument gives NA, any other NaN gives NaN, and
 * the routine is applied to everything else. */
private double roundR(double x, double dig) {
  if (isNA(x) || isNA(dig)) return naReal();
  if (std.math.isNaN(x) || std.math.isNaN(dig)) return double.nan;
  return froundR(x, dig);
}

private double signifR(double x, double dig) {
  if (isNA(x) || isNA(dig)) return naReal();
  if (std.math.isNaN(x) || std.math.isNaN(dig)) return double.nan;
  return fprecR(x, dig);
}

/* Applies an element-wise function in D, allocating only the result vector
 * on the R side. f is an alias so the call can be inlined and vectorized. */
private Vector mapNative(alias f)(Vector v) {
  auto result = Vector(v.rows);
  foreach (i; 0..v.rows) {
    result.ptr[i] = f(v.ptr[i]);
  }
  return result;
}

private Vector mapNative(alias f)(double[] arr) {
  auto result = Vector(cast(long) arr.length);
  foreach (i, x; arr) {
    result.ptr[i] = f(x);
  }
  return result;
}

private Vector roundVec(double[] src, double dig) {
  auto result = Vector(cast(long) src.length);
  foreach (i, x; src) {
    result.ptr[i] = roundR(x, dig);
  }
  return result;
}

private Vector signifVec(double[] src, double dig) {
  auto result = Vector(cast(long) src.length);
  foreach (i, x; src) {
    result.ptr[i] = signifR(x, dig);
  }
  return result;
}

/* Reads the value of the digits argument from an option string such as
 * "digits=3" or "digits = 0". Returns false when the string has no numeric
 * digits argument, in which case the caller falls back to evaluating the
 * string in R, exactly as the mixin-generated versions did. */
private bool parseDigits(string opt, out double dig) {
  import std.string : indexOf, strip;
  import std.conv : parse, ConvException;
  auto s = opt.strip;
  auto pos = s.indexOf("digits");
  if (pos < 0) return false;
  s = s[pos + 6 .. $].strip; // skip past "digits"
  if (s.length == 0 || s[0] != '=') return false;
  s = s[1 .. $].strip;
  if (s.length == 0) return false;
  try {
    dig = parse!double(s);
    return true;
  } catch (ConvException) {
    return false;
  }
}

/* Scalar cores for the one-argument functions.
 *
 * abs follows R's do_abs (src/main/arithmetic.c), which is a plain fabs()
 * loop over the elements: no NaN handling at all, so the sign bit is cleared
 * and the payload of an NA or NaN is kept.
 *
 * sqrt, ceiling, floor and trunc go through R's math1 dispatcher (see
 * preserveNaN). sqrt uses the C library rather than std.math.sqrt because
 * the two can produce NaNs with different bit patterns for negative inputs;
 * the C library is what R uses. R additionally wraps sqrt in Rsqrt, which
 * returns perfect squares up to 11*11 exactly and passes -0. through;
 * both are guaranteed already by IEEE correct rounding of sqrt. */
private double absD(double x)     { return std.math.fabs(x); }
private double sqrtD(double x)    {
  import core.stdc.math : sqrt;
  return preserveNaN(x, sqrt(x));
}
private double ceilingD(double x) { return preserveNaN(x, std.math.ceil(x)); }
private double floorD(double x)   { return preserveNaN(x, std.math.floor(x)); }
private double truncD(double x)   { return preserveNaN(x, std.math.trunc(x)); }

double abs(double x) { return absD(x); }
int abs(int x) { return asIntegerR(absD(cast(double) x)); }
long abs(long x) { return cast(long) asIntegerR(absD(cast(double) x)); }
Vector abs(Vector v) { return mapNative!absD(v); }
Vector abs(double[] arr) { return mapNative!absD(arr); }

double sqrt(double x) { return sqrtD(x); }
int sqrt(int x) { return asIntegerR(sqrtD(cast(double) x)); }
long sqrt(long x) { return cast(long) asIntegerR(sqrtD(cast(double) x)); }
Vector sqrt(Vector v) { return mapNative!sqrtD(v); }
Vector sqrt(double[] arr) { return mapNative!sqrtD(arr); }

double ceiling(double x) { return ceilingD(x); }
int ceiling(int x) { return asIntegerR(ceilingD(cast(double) x)); }
long ceiling(long x) { return cast(long) asIntegerR(ceilingD(cast(double) x)); }
Vector ceiling(Vector v) { return mapNative!ceilingD(v); }
Vector ceiling(double[] arr) { return mapNative!ceilingD(arr); }

double floor(double x) { return floorD(x); }
int floor(int x) { return asIntegerR(floorD(cast(double) x)); }
long floor(long x) { return cast(long) asIntegerR(floorD(cast(double) x)); }
Vector floor(Vector v) { return mapNative!floorD(v); }
Vector floor(double[] arr) { return mapNative!floorD(arr); }

double trunc(double x) { return truncD(x); }
int trunc(int x) { return asIntegerR(truncD(cast(double) x)); }
long trunc(long x) { return cast(long) asIntegerR(truncD(cast(double) x)); }
Vector trunc(Vector v) { return mapNative!truncD(v); }
Vector trunc(double[] arr) { return mapNative!truncD(arr); }

/* Typed overloads: the number of digits is a plain integer. */
double round(double x, int digits) { return roundR(x, cast(double) digits); }
Vector round(Vector v, int digits) { return roundVec(v.ptr[0..v.rows], cast(double) digits); }
Vector round(double[] arr, int digits) { return roundVec(arr, cast(double) digits); }

double signif(double x, int digits) { return signifR(x, cast(double) digits); }
Vector signif(Vector v, int digits) { return signifVec(v.ptr[0..v.rows], cast(double) digits); }
Vector signif(double[] arr, int digits) { return signifVec(arr, cast(double) digits); }

/* Overloads taking the option string, as the mixin-generated versions did.
 * When the string contains a numeric digits argument it is parsed and the
 * computation happens in D; anything else is evaluated in R, as before. */
double round(double x, string opt = "digits = 0") {
  double dig;
  if (parseDigits(opt, dig)) return roundR(x, dig);
  return evalR("round(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

double round(long x, string opt = "digits = 0") {
  double dig;
  if (parseDigits(opt, dig)) return roundR(cast(double) x, dig);
  return evalR("round(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

Vector round(Vector v, string opt = "digits = 0") {
  double dig;
  if (parseDigits(opt, dig)) return roundVec(v.ptr[0..v.rows], dig);
  return Vector("round(" ~ v.name ~ ", " ~ opt ~ ")");
}

Vector round(double[] arr, string opt = "digits = 0") {
  double dig;
  if (parseDigits(opt, dig)) return roundVec(arr, dig);
  auto v = Vector(arr);
  return Vector("round(" ~ v.name ~ ", " ~ opt ~ ")");
}

double signif(double x, string opt = "digits = 6") {
  double dig;
  if (parseDigits(opt, dig)) return signifR(x, dig);
  return evalR("signif(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

double signif(long x, string opt = "digits = 6") {
  double dig;
  if (parseDigits(opt, dig)) return signifR(cast(double) x, dig);
  return evalR("signif(" ~ x.to!string ~ ", " ~ opt ~ ")").scalar!double;
}

Vector signif(Vector v, string opt = "digits = 6") {
  double dig;
  if (parseDigits(opt, dig)) return signifVec(v.ptr[0..v.rows], dig);
  return Vector("signif(" ~ v.name ~ ", " ~ opt ~ ")");
}

Vector signif(double[] arr, string opt = "digits = 6") {
  double dig;
  if (parseDigits(opt, dig)) return signifVec(arr, dig);
  auto v = Vector(arr);
  return Vector("signif(" ~ v.name ~ ", " ~ opt ~ ")");
}

/* removeNA: set to true to remove NA values before computing */
mixin(function1("sum"));

/* This is what we're generating with these mixins */
//~ double mean(RData obj, bool removeNA=false) {
  //~ if (removeNA) {
    //~ return evalR("mean(" ~ obj.name ~ ", na.rm=TRUE)").scalar;
  //~ } else {
    //~ return evalR("mean(" ~ obj.name ~ ")").scalar;
  //~ }
//~ }

mixin(function2("cosh"));
mixin(function2("sinh"));
mixin(function2("tanh"));
mixin(function2("acosh"));
mixin(function2("asinh"));
mixin(function2("atanh"));

mixin(function3("cumsum"));
mixin(function3("cumprod"));
mixin(function3("cummax"));
mixin(function3("cummin"));

mixin(function4("log", "log", "base = exp(1)"));
mixin(function4("logb", "log", "base = exp(1)"));
mixin(function2("log10"));
mixin(function2("log2"));
mixin(function2("log1p"));
mixin(function2("exp"));
mixin(function2("expm1"));

mixin(function6("prod", "prod", "na.rm = FALSE"));
mixin(function7("range", "range", "na.rm = FALSE, finite = FALSE"));
mixin(function7("rank", "rank", "na.last = TRUE, ties.method = 'average'"));

mixin(function3("rev"));

Vector seq(double from, double including, double by) {
  return Vector("seq(" ~ from.to!string ~ ", " ~ including.to!string ~ ", " ~ by.to!string ~ ")");
}

mixin(function7("sort", "sort", "decreasing = FALSE, na.last = NA"));

List summary(Vector x) {
  return List("as.list(summary(" ~ x.name ~ "))");
}

List summary(double[] x) {
  return summary(Vector(x));
}

/* For a single quantile of a series, use this */
//~ double quantile(T)(T x, double q) {
  //~ return evalR("quantile(" ~ x.name ~ ", " ~ q.to!string ~ ")").scalar;
//~ }

/* For the full functionality of the quantiles function, use this struct. */
struct Quantiles {
  Vector probs;
  bool narm = false;
  long type = 7;
  
  this(Vector _probs) {
    probs = _probs;
  }
  
  this(T)(T _probs) {
    probs = Vector(_probs);
  }
  
  Vector values(T)(T x) {
    string probsPart;
    string narmPart;
    if (narm) {
      narmPart = ", na.rm=TRUE";
    } else {
      narmPart = ", na.rm=FALSE";
    }
    return Vector("quantile(" ~ x.name ~ ", probs=" ~ probs.name ~ narmPart ~ ", type=" ~ type.to!string ~ ")");
  }
  
  double value(T)(T x) {
    string narmPart;
    if (narm) {
      narmPart = ", na.rm=TRUE";
    } else {
      narmPart = ", na.rm=FALSE";
    }
    return Vector("quantile(" ~ x.name ~ ", probs=" ~ probs[0].to!string ~ narmPart ~ ", type=" ~ type.to!string ~ ")");
  }
}

/* These are fundamental building blocks, so they should be fast.
 * Speed isn't be an issue for a large vector inside R, but we need to be
 * performant for double[] as well. */
double mean(double x) {
  return x;
}

double median(double x) {
	return x;
}

double sum(double x) {
	return x;
}

double max(double x) {
	return x;
}

double min(double x) {
	return x;
}

version(mir) {
	/* If you don't want to remove NaN values, so if there are any, it
	 * returns double.nan. */
	double mean(double[] x) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.mean(x);
	}

	/* If you want the mean of a Vector or Matrix, can avoid calling into R
	 * Returns double.nan if any missing values. */
	double mean(T)(T v) {
		return mean(v.ptr[0..v.length]);
	}

	/* Maybe a better way to do this, but it allows me to pass the filtered
	 * values to this function without first converting to double[]. */
	double mean(string filtered, T)(T v) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.mean(v);
	}

	/* This is hopefully faster than shipping it to R. */
	double mean(double[] x, bool narm=false) {
		if (!narm) {
			return mean(x);
		}
		import std.math.traits: isNaN;
		import std.algorithm.iteration: filter;
		return mean!""(x.filter!(a => !isNaN(a)));
	}

	double mean(T)(T x, bool narm=false) {
		return mean(x.ptr[0..x.length], narm);
	}

	/* If you want to trim, it's going to R. It would be a lot of work for
	 * a minor use case. The cost of copying at that point is small
	 * relative to all the other stuff that needs to be done for a trimmed
	 * mean calculation. */
	double mean(double[] x, double trim=0, bool narm=false) {
		return mean(Vector(x), trim, narm);
	}

	double mean(T)(T v, double trim=0, bool narm=false) {
		return evalR("mean(" ~ v.name ~ ", trim=" ~ trim.to!string ~ ", na.rm=" ~ boolString(narm) ~ ")").scalar;
	}

	/* If you don't want to remove NaN values, so if there are any, it
	 * returns double.nan. */
	double median(double[] x) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.median(x);
	}

	/* If you want the mean of a Vector or Matrix, can avoid calling into R
	 * Returns double.nan if any missing values. */
	double median(T)(T v) {
		return median(v.ptr[0..v.length]);
	}

	/* Maybe a better way to do this, but it allows me to pass the filtered
	 * values to this function without first converting to double[]. */
	double median(string filtered, T)(T v) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.median(v);
	}

	/* This is hopefully faster than shipping it to R. */
	double median(double[] x, bool narm=false) {
		if (!narm) {
			return mean(x);
		}
		import std.math.traits: isNaN;
		import std.algorithm.iteration: filter;
		return median!""(x.filter!(a => !isNaN(a)).array);
	}

	double median(T)(T x, bool narm=false) {
		return median(x.ptr[0..x.length], narm);
	}

	/* If you don't want to remove NaN values, so if there are any, it
	 * returns double.nan. */
	double sum(double[] x) {
		import mir.math.sum;
		return mir.math.sum.sum!"fast"(x);
	}

	/* If you want the sum of a Vector or Matrix, can avoid calling into R
	 * Returns double.nan if any missing values. */
	double sum(T)(T v) {
		return sum(v.ptr[0..v.length]);
	}

	/* Maybe a better way to do this, but it allows me to pass the filtered
	 * values to this function without first converting to double[]. */
	double sum(string filtered, T)(T v) {
		import mir.math.sum;
		return mir.math.sum.sum!"fast"(v);
	}

	/* This is hopefully faster than shipping it to R. */
	double sum(double[] x, bool narm=false) {
		if (!narm) {
			return sum(x);
		}
		import std.math.traits: isNaN;
		import std.algorithm.iteration: filter;
		return sum!""(x.filter!(a => !isNaN(a)));
	}

	double sum(T)(T x, bool narm=false) {
		return sum(x.ptr[0..x.length], narm);
	}


	/* Returns NaN if any are NaN */
	double max(double[] x) {
		import std.algorithm.iteration: fold;
		import std.math.traits: isNaN;
		return x.fold!((a,b) => a.isNaN || b.isNaN? real.nan: a < b? b: a);
	}

	double max(T)(T x) {
		return max(x.ptr[0..x.length]);
	}

	/* Set narm to true to remove NaN values first */
	double max(double[] x, bool narm=false) {
		if (!narm) {
			return max(x);
		}
		import std.algorithm.searching: maxElement;
		import std.algorithm.iteration: filter;
		import std.math.traits: isNaN;
		auto tmp = x.filter!(a => !isNaN(a));
		if (tmp.empty) {
			return double.nan;
		} else {
			return tmp.maxElement;
		}
	}

	double max(T)(T x, bool narm=false) {
		if (!narm) {
			return max(x);
		} else {
			return max(x.ptr[0..x.length]);
		}
	}

	/* Returns NaN if any are NaN */
	double min(double[] x) {
		import std.algorithm.iteration: fold;
		import std.math.traits: isNaN;
		return x.fold!((a,b) => a.isNaN || b.isNaN? real.nan: a < b? a: b);
	}

	double min(T)(T x) {
		return min(x.ptr[0..x.length]);
	}

	/* Set narm to true to remove NaN values first */
	double min(double[] x, bool narm=false) {
		if (!narm) {
			return max(x);
		}
		import std.algorithm.searching: minElement;
		import std.algorithm.iteration: filter;
		import std.math.traits: isNaN;
		auto tmp = x.filter!(a => !isNaN(a));
		if (tmp.empty) {
			return double.nan;
		} else {
			return tmp.minElement;
		}
	}

	double min(T)(T x, bool narm=false) {
		if (!narm) {
			return min(x);
		} else {
			return min(x.ptr[0..x.length], true);
		}
	}

	double sd(double[] x) {
		import mir.math.stat;
		return mir.math.stat.standardDeviation(x);
	}

	double sd(T)(T x) {
		return sd(x.ptr[0..x.length]);
	}

	double sd(double[] x, bool narm=false) {
		if (!narm) {
			return sd(x);
		} else {
			import std.algorithm.iteration: filter;
			import std.math.traits: isNaN;
			import mir.math.stat;
			return mir.math.stat.standardDeviation(x.filter!(a => !isNaN(a)));
		}
	}

	double sd(T)(T x, bool narm=false) {
		return sd(x.ptr[0..x.length], narm);
	}

	double var(double[] x) {
		import mir.math.stat;
		return mir.math.stat.variance(x);
	}

	double var(T)(T x) {
		return var(x.ptr[0..x.length]);
	}

	double var(double[] x, bool narm=false) {
		if (!narm) {
			return var(x);
		} else {
			import std.algorithm.iteration: filter;
			import std.math.traits: isNaN;
			import mir.math.stat;
			return mir.math.stat.variance(x.filter!(a => !isNaN(a)));
		}
	}

	double var(T)(T x, bool narm=false) {
		return var(x.ptr[0..x.length], narm);
	}

	double quantile(double[] x, double p) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.quantile(x, p);
	}

	/* By default, double.nan is counted as the median of the others */
	double quantile(double[] x, double p, bool narm) {
		if (!narm) {
			return quantile(x, p);
		} else {
			import std.algorithm.iteration: filter;
			import std.math.traits: isNaN;
			return quantile(x.filter!(a => !isNaN(a)).array, p);
		}
	}

	double quantile(T)(T x, double p) {
		return quantile(x.ptr[0..x.length], p);
	}

	double quantile(T)(T x, double p, bool narm) {
		return quantile(x.ptr[0..x.length], p, narm);
	}

	double[] quantile(double[] x, double[] p) {
		import mir.stat.descriptive.univariate;
		return mir.stat.descriptive.univariate.quantile!("type7", false, true)(x, p.dup).array;
	}

	double[] quantile(T)(T x, double[] p) {
		return quantile(x.ptr[0..x.length], p.dup);
	}

	double[] quantile(double[] x, double[] p, bool narm) {
		if (!narm) {
			return quantile(x, p);
		} else {
			import mir.stat.descriptive.univariate;
			import std.algorithm.iteration: filter;
			import std.math.traits: isNaN;
			return mir.stat.descriptive.univariate.quantile!("type7", false, true)(x.filter!(a => !isNaN(a)).array, p.dup).array;
		}
	}

	double[] quantile(T)(T x, double[] p, bool narm) {
		if (!narm) {
			return quantile(x, p);
		} else {
			return quantile(x.ptr[0..x.length], p.dup, narm);
		}
	}
// Not using Mir, use dstats and Phobos instead
// It's easiest just to add Mir as a dependency and call it directly if that's what you want
// I'm going to strip down dstats as much as possible
} else {
	double mean(double[] x) {
		import dstats.summary: mean;
		return mean(x);
	}
	
	double mean(Vector v) {
		return mean(v.ptr[0..v.rows]);
	}

	double median(double[] x) {
		import dstats.summary: median;
		return median(x);
	}
	
	double median(Vector v) {
		return median(v.ptr[0..v.rows]);
	}
	
	double sum(double[] x) {
		import dstats.summary: sum;
		return sum(x);
	}
	
	double sum(Vector v) {
		return sum(v.ptr[0..v.rows]);
	}
	
	double max(double[] x) {
		import std.algorithm.searching: maxElement;
		return maxElement(x);
	}
	
	double max(Vector v) {
		return max(v.ptr[0..v.rows]);
	}
	
	double min(double[] x) {
		import std.algorithm.searching: minElement;
		return minElement(x);
	}
	
	double min(Vector v) {
		return min(v.ptr[0..v.rows]);
	}
	
	double sd(double[] x) {
		import dstats.summary: stdev;
		return stdev(x);
	}
	
	double sd(Vector v) {
		return sd(v.ptr[0..v.rows]);
	}
	
	double var(double[] x) {
		import dstats.summary: variance;
		return variance(x);
	}
	
	double var(Vector v) {
		return var(v.ptr[0..v.rows]);
	}
	
	// Warning: Converts to Vector and then calls the R function
	// If doing many times, use Mir by setting the version to mir
	double quantile(double[] x, double p) {
		auto rx = Vector(x);
		return quantile(rx, p);
	}
	
	Vector quantile(double[] x, double[] p) {
		auto rx = Vector(x);
		auto rp = Vector(p);
		return quantile(rx, rp);
	}
	
	double quantile(Vector v, double p) {
		return Rf_asReal(evalR(`quantile(` ~ v.name ~ `, probs = ` ~ p.to!string ~ `)`));
	}
	
	Vector quantile(Vector v, double[] p) {
		auto rp = Vector(p);
		return quantile(v, rp);
	}
	
	Vector quantile(Vector v, Vector p) {
		return Vector(`quantile(` ~ v.name ~ `, probs = ` ~ p.name ~ `)`);
	}
	
	/* x will be partially sorted so dup if you don't want that */
	double fastQuantile(double * x, long k, double p) {
		import std.algorithm.sorting: partialSort;
		double quantileIndex = (k-1).to!double*p;
		long upper = ceiling(quantileIndex).to!long;
		x[0..k].partialSort(upper);
		return fastestQuantile(x, k, p);
	}
	
	double fastQuantile(double[] x, double p) {
		return fastQuantile(x.ptr, x.length, p);
	}
	
	double[] fastQuantile(double * x, long k, double[] ps) {
		double[] result;
		foreach(p; ps) {
			result ~= fastQuantile(x, k, p);
		}
		return result;
	}
	
	double[] fastQuantile(double[] x, double[] ps) {
		double[] result;
		foreach(p; ps) {
			result ~= fastQuantile(x, p);
		}
		return result;
	}
	
	/* Assumes x is sorted in increasing order */
	double fastestQuantile(double * x, long k, double p) {
		double quantileIndex = (k-1).to!double*p;
		long lower = floor(quantileIndex).to!long;
		long upper = lower+1;
		if (lower == k) {
			return x[k-1];
		} else if (upper == 0) {
			return x[0];
		} else {
      // What is i?
			double weightCeiling = quantileIndex - floor(quantileIndex);
			double weightFloor = 1-weightCeiling;
			return weightFloor*x[lower] + weightCeiling*x[upper];
		}
	}
	
	double fastestQuantile(double[] x, double p) {
		return fastestQuantile(x.ptr, x.length, p);
	}
	
	double[] fastestQuantile(double[] x, double[] ps) {
		double[] result;
		foreach(p; ps) {
			result ~= fastestQuantile(x, p);
		}
		return result;
	}
	
	double[] fastestQuantile(double * x, long k, double[] ps) {
		double[] result;
		foreach(p; ps) {
			result ~= fastestQuantile(x, k, p);
		}
		return result;
	}
}

string boolString(bool x) {
	if (x) {
		return "TRUE";
	} else {
		return "FALSE";
	}
}
