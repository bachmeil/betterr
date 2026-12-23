module betterr.rdata;

import betterr.r;
import std.conv, std.exception, std.stdio;
import std.typecons : SafeRefCounted;

/* RData holds any R object (SEXP) from D: a vector, matrix, list,
 * data frame, or anything else.
 *
 * Lifetime management (design: docs/rdata-redesign.md): the object is
 * held with R's preserve list (R_PreserveObject / R_ReleaseObject),
 * NOT by binding it to a variable name in R's global environment.
 * Reference counting is automated by SafeRefCounted: copies share the
 * payload, and when the last copy is destroyed the payload's
 * destructor releases the object with direct C calls - no R code is
 * parsed or evaluated during cleanup, and nothing happens at all if
 * R has already been closed (the rActive() check).
 *
 * Migration step 5 complete: the legacy on-demand name binding
 * (.name, genRName, bindName, update(), the .data compat property,
 * the name-binding constructor) has been deleted. Objects reach R
 * exclusively through callR (betterr.rcall), which hands R the
 * objects directly and needs no names. */

struct RData {
  private static struct Payload {
    Robj x = null;

    /* Direct C calls only: no parsing, no evaluation, no allocation.
     * Skipped entirely when R is no longer running. */
    @nogc ~this() {
      if (x !is null && rActive()) {
        R_ReleaseObject(x);
      }
    }
  }

  private SafeRefCounted!Payload payload;

  /* Shorthand for the shared payload. */
  private @property ref Payload pay() {
    return payload.refCountedPayload();
  }

  /* Takes ownership of an R object: preserves it so R's garbage
   * collector cannot collect it. The object may be protected or
   * unprotected on entry; it is protected across the preserve call
   * because R_PreserveObject itself allocates. */
  this(Robj x) {
    enforce(x !is null, "RData: cannot hold a null R object");
    Rf_protect(x);
    R_PreserveObject(x);
    Rf_unprotect(1);
    payload = SafeRefCounted!Payload(Payload(x));
  }

  /* Evaluates R code and holds the result. */
  this(string code) {
    this(evalR(code));
  }

  /* The held R object. Read-only: to replace it use reset(), which
   * does the preserve/release bookkeeping. Returns null when this
   * RData holds nothing; does not allocate. */
  @property Robj x() {
    if (!payload.refCountedStore.isInitialized) return null;
    return payload.refCountedPayload().x;
  }

  /* True when this RData holds an R object, i.e. the argument was
   * set. Generated wrappers (base/, cran/) use this to decide
   * whether to include an argument in the call. Does not allocate.
   * Note: an RData holding R's NULL object counts as set - the user
   * explicitly passed NULL. */
  @property bool isSet() {
    if (!payload.refCountedStore.isInitialized) return false;
    return payload.refCountedPayload().x !is null;
  }

  /* Replaces the held object with newx: preserves newx and releases
   * the old object. newx may be protected or unprotected on entry. */
  void reset(Robj newx) {
    enforce(newx !is null, "RData.reset: null R object");
    Rf_protect(newx);
    R_PreserveObject(newx);
    Robj oldx = pay.x;
    pay.x = newx;
    Rf_unprotect(1);
    if (oldx !is null && rActive()) {
      R_ReleaseObject(oldx);
    }
  }

  /* Releases the object immediately rather than waiting for the last
   * reference to die. Only call this if you know what you're doing:
   * other RData copies sharing this payload will see a null object. */
  void free(bool printmsg = false)(string msg="") {
    static if (printmsg) {
      writeln("Freeing RData manually: ", msg);
    }
    if (pay.x !is null && rActive()) {
      R_ReleaseObject(pay.x);
    }
    pay.x = null;
  }

  /* Applies an R function to the held object and returns the result.
   * Goes through callR, so no name is bound (migration step 5).
   * Returns RData (preserved) rather than a bare Robj. The import
   * is function-local to avoid a module-level cycle with rcall. */
  RData apply(string fn) {
    import betterr.rcall : callR, arg;
    return callR(fn, arg("", this));
  }

  RData classInfo() {
    return apply("class");
  }

  /* Converts the held object to a D type. Scalar types go through
   * r.d's scalar template; any wrapper type with a this(RData)
   * constructor (Vector, Matrix, List, and future types) works
   * without changes to this module. */
  T as(T)() {
    static if (is(T == string)) {
      return x.scalar!string;
    } else static if (is(T == bool)) {
      return x.scalar!int.to!bool;
    } else static if (is(T == double) || is(T == int) ||
                     is(T == long) || is(T == ulong)) {
      return x.scalar!T;
    } else static if (is(typeof(T(this)))) {
      return T(this);
    } else {
      static assert(false, "RData.as: no conversion to " ~ T.stringof);
    }
  }

  string toString() {
    printR(x);
    return "";
  }

  void print(string msg="") {
    if (msg != "") { writeln(msg, ":"); }
    printR(x);
  }
}
