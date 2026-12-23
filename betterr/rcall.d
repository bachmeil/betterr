module betterr.rcall;

/* Generic calls into R, giving access to every installed package
 * without writing a wrapper per function.
 *
 * Usage:
 *   auto m = callR("stats::median", arg("x", v));
 *   auto p = callR("paste", arg("a", "hello"), arg("b", "world"));
 *   auto f = callR("lm", arg("formula", rawCode("y ~ x")), arg("data", df));
 *
 * Arguments are passed BY NAME, and any argument you do not pass is
 * omitted from the call, so R applies its own defaults. This is what
 * guarantees the same arguments and defaults as calling the function
 * from R directly, including expression defaults and missing()
 * semantics. Argument names are plain strings, so R names containing
 * dots (na.rm, lag.max) need no mangling.
 *
 * The call is built as an R language object through the C API and
 * evaluated with R_tryEval, never by parsing a string. Two consequences:
 * string arguments cannot break the call no matter what characters they
 * contain, and R errors are reported as D exceptions. This is unlike
 * evalR, which aborts the whole process on an R error because evalInR
 * throws a C++ exception. Note that R still prints the error message to
 * stderr when the error is caught; the exception carries the same
 * message.
 *
 * The result is an RData holding the result through R's preserve
 * list (no variable name is bound in R),
 * so it works with everything else in betterr: Vector(rd),
 * rd.as!double, printR(rd.x), and it is released when the last
 * reference is destroyed.
 *
 * Argument types: RData and everything aliasing to it (Vector, Matrix,
 * List, DataFrame, IntVector, BoolVector, StringVector) is passed as
 * the underlying R object; double/float become R doubles, int becomes
 * an R integer, long becomes an R double (R has no 64-bit integer),
 * bool becomes an R logical, string becomes an R character vector of
 * length 1, RawCode (see rawCode) is evaluated in R first, and Robj is
 * passed through unchanged. Keep the RData objects you pass alive until
 * the call returns; their preserved objects back the arguments handed
 * to R.
 *
 * Unqualified function names ("mean") are resolved with base::get from
 * the global environment and search path. Qualified names
 * ("pkg::fn") go through base::`::`, which loads the package namespace
 * on demand. Resolved functions are cached and preserved for the life
 * of the process.
 */

import betterr.r, betterr.rdata;
import std.conv, std.exception, std.string, std.sumtype, std.utf;

/* R's LANGSXP type tag, for call objects built with Rf_allocSExp. */
private enum LANGSXP = 6;

/* Raw R code, evaluated in R's global environment when the call is
 * built. Use it for arguments that have no D representation, such as
 * formulas, functions, or expressions. Parse and evaluation errors are
 * reported as exceptions, not process aborts. */
struct RawCode {
  string code;
}

RawCode rawCode(string code) {
  return RawCode(code);
}

/* Marker for a MISSING argument in a call, e.g. the empty second
 * index in x[i, ]. Pass missingArg() as an argument value:
 *
 *   callR("[", [arg("", m), arg("", 2), arg("", missingArg())])
 *
 * builds the call m[2, ]. (migration step 4, see
 * docs/rdata-redesign.md.) */
struct MissingArg {}

MissingArg missingArg() {
  return MissingArg();
}

/* Parses an option string of the form "name = value, name2 = value2"
 * into named arguments for callR. This keeps the string-option API of
 * the older baser.d mixins working without binding variable names in
 * R (migration step 4, see docs/rdata-redesign.md). Values stay as
 * raw R code and are evaluated by R itself (via rawCode), so any R
 * expression works as a value: "base = exp(1)",
 * "ties.method = 'average'", "na.last = NA". Segments without '='
 * become unnamed (positional) arguments. Splitting respects quotes
 * and brackets, so values may contain commas. Best effort: malformed
 * input (unclosed quotes/brackets) drops the trailing segment rather
 * than guessing. */
NamedArg[] optArgs(string opt) {
  import std.string : strip;
  NamedArg[] result;
  size_t start = 0;
  int depth = 0;
  char quote = 0;
  bool escaped = false;
  for (size_t i = 0; i <= opt.length; i++) {
    char c = i < opt.length ? opt[i] : ','; // sentinel emits the last segment
    if (escaped) { escaped = false; continue; }
    if (quote) {
      if (c == '\\') escaped = true;
      else if (c == quote) quote = 0;
      continue;
    }
    if (c == '\'' || c == '"') { quote = c; continue; }
    if (c == '(' || c == '[' || c == '{') { depth++; continue; }
    if (c == ')' || c == ']' || c == '}') { depth--; continue; }
    if (c == ',' && depth == 0) {
      auto segment = opt[start..i].strip;
      start = i + 1;
      if (segment.length == 0) continue;
      auto eq = topLevelEq(segment);
      if (eq == size_t.max) {
        result ~= arg("", rawCode(segment));
      } else {
        auto nm = segment[0..eq].strip;
        auto code = segment[eq+1..$].strip;
        if (nm.length && code.length) {
          result ~= arg(nm, rawCode(code));
        }
      }
    }
  }
  return result;
}

/* Finds the first top-level '=' that is an assignment (not part of
 * ==, <=, >=, !=), respecting quotes and brackets. Returns
 * size_t.max when there is none. */
private size_t topLevelEq(const(char)[] s) {
  int depth = 0;
  char quote = 0;
  bool escaped = false;
  for (size_t i = 0; i < s.length; i++) {
    char c = s[i];
    if (escaped) { escaped = false; continue; }
    if (quote) {
      if (c == '\\') escaped = true;
      else if (c == quote) quote = 0;
      continue;
    }
    if (c == '\'' || c == '"') { quote = c; continue; }
    if (c == '(' || c == '[' || c == '{') { depth++; continue; }
    if (c == ')' || c == ']' || c == '}') { depth--; continue; }
    if (c == '=' && depth == 0) {
      char prev = i > 0 ? s[i-1] : '\0';
      char next = i + 1 < s.length ? s[i+1] : '\0';
      if (next == '=' || prev == '=' || prev == '<' || prev == '>' || prev == '!') continue;
      return i;
    }
  }
  return size_t.max;
}

alias RArgValue = SumType!(Robj, double, int, long, bool, string, RawCode, MissingArg);

struct NamedArg {
  string name;
  RArgValue value;
}

/* Creates a named argument for callR. The value is converted to its R
 * representation when the call is built, not here, so freshly allocated
 * R objects are always created inside the protected region of the call. */
NamedArg arg(T)(string name, T value) {
  return NamedArg(name, toRArgValue(value));
}

private RArgValue toRArgValue(T)(T value) {
  static if (is(T == RArgValue)) {
    return value;
  } else static if (is(T : RData)) {
    /* Vector, Matrix, List, DataFrame, IntVector, BoolVector and
     * StringVector all alias to RData. */
    RData rd = value;
    return RArgValue(rd.x);
  } else static if (is(T == Robj)) {
    return RArgValue(value);
  } else static if (is(T == RawCode)) {
    return RArgValue(value);
  } else static if (is(T == MissingArg)) {
    return RArgValue(value);
  } else static if (is(T == string)) {
    return RArgValue(value);
  } else static if (is(T == bool)) {
    return RArgValue(value);
  } else static if (is(T == int)) {
    return RArgValue(value);
  } else static if (is(T == long)) {
    return RArgValue(value);
  } else static if (is(T == double) || is(T == float)) {
    return RArgValue(cast(double) value);
  } else {
    static assert(false, "callR: cannot pass an argument of type " ~ T.stringof);
  }
}

/* Wraps any argument value (scalar, string, raw code, RData, ...) and
 * returns it as an RData (preserved, no name bound). Generated wrappers
 * type
 * their data parameters as RData, which Vector/Matrix/... convert to
 * implicitly via alias this; scalars have no implicit conversion to
 * RData, so pass them through rwrap when a parameter is RData-typed
 * (typically required scalar arguments such as rnorm's n):
 *
 *   auto draws = rnorm(n: rwrap(100), mean: 0.5); */
RData rwrap(T)(T v) {
  Robj obj = valueSEXP(toRArgValue(v)); // protected, see valueSEXP
  auto rd = RData(obj);                 // preserves obj; no name is bound
  Rf_unprotect(1);                      // obj is reachable via the preserve list
  return rd;
}

/* Returns a dataset (or any exported object) from an installed R
 * package as an RData:
 *
 *   auto cars   = packageData("cars", "datasets");
 *   auto boston = packageData("Boston", "MASS");
 *   auto fit    = lm(formula: rwrap(rawCode("dist ~ speed")), data: cars).send;
 *
 * Uses base::getExportedValue - the same mechanism as R's pkg::name -
 * so lazy-loaded package data works and the package namespace is
 * loaded on demand. Arguments are passed by name through callR, so
 * no R code is built from the inputs. Throws a catchable Exception if
 * the package is not installed or the name is not found in it.
 *
 * Note: this covers exported objects and lazy-data packages (the
 * modern default). Old-style packages whose data must be loaded with
 * data() are not covered; use rwrap(rawCode("data(...)")) for those. */
RData packageData(string name, string pkg) {
  return callR("base::getExportedValue", arg("ns", pkg), arg("name", name));
}

/* Calls an R function and returns the result as an RData (preserved,
 * no name bound). Arguments are passed by name; omit any argument
 * to let R apply its default. Throws Exception on R errors (unknown
 * package, unknown function, unused argument, errors raised inside the
 * function) instead of aborting the process the way evalR does. */
RData callR(string fn, NamedArg[] args...) {
  return callClosure(getClosure(fn), args, "calling " ~ fn);
}

/* Calls an already-resolved R closure with the given arguments. Use
 * this for closures built by rawCode/rwrap rather than resolved by
 * name - e.g. the function factories in betterr.dfunc that capture
 * external pointers passed as arguments (migration step 4, see
 * docs/rdata-redesign.md). */
RData callR(Robj fn, NamedArg[] args...) {
  return callClosure(fn, args, "calling closure");
}

private RData callClosure(Robj closure, NamedArg[] args, string what) {
  /* Every argument value is protected from the moment it is created
   * until the call has been evaluated, so nothing can be collected
   * while the call is being built or evaluated. */
  int nvalues = 0;
  scope(exit) { if (nvalues > 0) Rf_unprotect(nvalues); }

  Robj[] values;
  string[] names;
  foreach (a; args) {
    Robj v = valueSEXP(a.value); // protected, see valueSEXP's contract
    nvalues++;
    values ~= v;
    names ~= a.name;
  }

  Robj result = evalCall(closure, values, names, what); // protected
  nvalues++;

  auto rd = RData(result);  // preserves the result; no name is bound
  Rf_unprotect(1);          // result is reachable via the preserve list now
  nvalues--;
  return rd;                           // scope(exit) releases the arguments
}

/* ------------------------------------------------------------------
 * Internals
 * ------------------------------------------------------------------ */

/* Converts a D-side argument to an R object. CONTRACT: the returned
 * object is PROTECTED; the caller must unprotect it exactly once. */
private Robj valueSEXP(RArgValue v) {
  /* Handler order matters: SumType.match maps each case to the FIRST
   * handler that can accept it. bool converts implicitly to int, and
   * int, long and bool convert implicitly to double, so the handlers
   * must go from most to least specific or some become unreachable. */
  return v.match!(
    (Robj obj)    => Rf_protect(obj),
    (bool b)      => Rf_protect(Rf_ScalarLogical(b ? 1 : 0)),
    (int i)       => Rf_protect(Rf_ScalarInteger(i)),
    (long l)      => Rf_protect(Rf_ScalarReal(cast(double) l)),
    (string s)    => Rf_protect(Rf_mkString(toUTFz!(char*)(s))),
    (RawCode rc)  => evalRawCode(rc.code),
    (MissingArg m) => Rf_protect(R_MissingArg),
    (double d)    => Rf_protect(Rf_ScalarReal(d))
  );
}

/* Builds the call fn(args...) with the given argument names (empty
 * string means unnamed) and evaluates it in R's global environment with
 * R_tryEval. The argument objects must be protected or otherwise
 * reachable across this call. CONTRACT: returns the result PROTECTED;
 * the caller must unprotect it exactly once. Throws Exception on R
 * error, with R's error message. */
private Robj evalCall(Robj fn, Robj[] args, string[] names, string what) {
  Robj call = Rf_protect(Rf_allocSExp(LANGSXP));
  bool callProtected = true;
  scope(exit) { if (callProtected) Rf_unprotect(1); }

  SETCAR(call, fn);
  Robj tail = call;
  foreach (i, a; args) {
    Robj cell = Rf_protect(Rf_cons(a, R_NilValue));
    if (names[i].length > 0) {
      /* Installed symbols live in R's symbol table and need no
       * protection of their own. */
      SET_TAG(cell, Rf_install(toUTFz!(char*)(names[i])));
    }
    SETCDR(tail, cell);
    tail = cell;
    Rf_unprotect(1); // cell is reachable from the call now
  }

  int err = 0;
  Robj result = R_tryEval(call, R_GlobalEnv, &err);
  Rf_unprotect(1);
  callProtected = false;
  if (err) {
    throw new Exception("R error " ~ what ~ ": " ~ fromStringz(R_curErrorBuf()).idup);
  }
  return Rf_protect(result);
}

/* Evaluates raw R code safely: through base::parse and base::eval via
 * R_tryEval, so parse and evaluation errors become exceptions instead
 * of aborting the process through evalR. CONTRACT: returns the result
 * PROTECTED; the caller must unprotect it exactly once. */
private Robj evalRawCode(string code) {
  bootstrap();
  int nprotect = 0;
  scope(exit) { if (nprotect > 0) Rf_unprotect(nprotect); }

  Robj codeStr = Rf_protect(Rf_mkString(toUTFz!(char*)(code)));
  nprotect++;
  Robj expr = evalCall(parseFn, [codeStr], ["text"], "parsing raw code");
  nprotect++;
  Robj result = evalCall(evalFn, [expr], ["expr"], "evaluating raw code");
  nprotect++;

  /* Stack top to bottom: result, expr, codeStr. Pop all three and
   * re-protect the result; no R allocation happens in between. */
  Rf_unprotect(3);
  nprotect = 0;
  return Rf_protect(result);
}

/* ------------------------------------------------------------------
 * Function resolution
 * ------------------------------------------------------------------ */

private Robj[string] closureCache;
private bool bootstrapped = false;
private Robj getFn, colonColonFn, parseFn, evalFn;

/* Resolves base functions once, with constant expressions that cannot
 * fail. Nothing derived from user input may go through evalR: evalInR
 * throws a C++ exception on R error, which aborts the process. */
private void bootstrap() {
  if (bootstrapped) return;
  getFn        = preserveEval("base::get");
  colonColonFn = preserveEval("base::`::`");
  parseFn      = preserveEval("base::parse");
  evalFn       = preserveEval("base::eval");
  bootstrapped = true;
}

private Robj preserveEval(string code) {
  Robj obj = evalR(code);
  Rf_protect(obj);
  R_PreserveObject(obj);
  Rf_unprotect(1);
  return obj;
}

/* Resolves a function name to its closure, caching and preserving the
 * result. "pkg::fn" goes through base::`::` (loading the namespace on
 * demand); a bare name goes through base::get from the global
 * environment. Both are evaluated with R_tryEval, so an unknown package
 * or name is an exception, not a crash. */
private Robj getClosure(string fn) {
  bootstrap();
  if (auto p = fn in closureCache) {
    return *p;
  }

  int nprotect = 0;
  scope(exit) { if (nprotect > 0) Rf_unprotect(nprotect); }

  Robj closure;
  auto pos = indexOf(fn, "::");
  if (pos >= 0) {
    Robj pkgStr = Rf_protect(Rf_mkString(toUTFz!(char*)(fn[0 .. pos])));
    nprotect++;
    Robj nameStr = Rf_protect(Rf_mkString(toUTFz!(char*)(fn[pos + 2 .. $])));
    nprotect++;
    closure = evalCall(colonColonFn, [pkgStr, nameStr], ["", ""], "resolving '" ~ fn ~ "'");
    nprotect++;
    /* Stack top to bottom: closure, nameStr, pkgStr. Pop all three and
     * re-protect the closure; no R allocation happens in between. */
    Rf_unprotect(3);
    nprotect = 0;
    Rf_protect(closure);
  } else {
    Robj nameStr = Rf_protect(Rf_mkString(toUTFz!(char*)(fn)));
    nprotect++;
    closure = evalCall(getFn, [nameStr], [""], "resolving '" ~ fn ~ "'");
    nprotect++;
    /* Stack top to bottom: closure, nameStr. */
    Rf_unprotect(2);
    nprotect = 0;
    Rf_protect(closure);
  }
  /* closure is protected here and nprotect is 0, so scope(exit) leaves
   * it alone; the code below manages it explicitly. */

  if (!Rf_isFunction(closure)) {
    Rf_unprotect(1);
    throw new Exception("'" ~ fn ~ "' did not resolve to an R function");
  }
  R_PreserveObject(closure);
  Rf_unprotect(1);
  closureCache[fn] = closure;
  return closure;
}
