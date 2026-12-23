module betterr.array;
import betterr.rdata;
import betterr.r, betterr.rcall;
import betterr.matrix, betterr.vector;
import std.conv, std.exception, std.range, std.stdio;

struct RArray {
  long dims;
  long[] lengths;
  long length;
  RData data;
  double * ptr;
  alias data this;

  this(string code) {
    data = RData(code);
    ptr = REAL(data.x);
  }

  /* Migration step 4: construct directly from an R object. */
  this(RData rd) {
    data = rd;
    ptr = REAL(data.x);
  }

  this(long[] dd ...) {
    dims = dd.length;
    lengths = dd;
    length = 1;
    string tmp;
    foreach(ii, d; dd) {
      length *= d;
      if (ii > 0) {
        tmp ~= ", ";
      }
      tmp ~= d.to!string;
    }
    this("array(0.0, dim=c(" ~ tmp ~ "))");
  }
  
  double opIndex(long[] dd ...) {
    enforce(dd.length == dims, "Wrong number of dimensions on RArray");
    long start = 0;
    long end = length;
    double result;
    foreach(_ii; 0..dims) {
      long ii = (dims - 1) - _ii;
      if (ii == 0) {
        result = ptr[start+dd[ii]];
      } else {
        long sublength = end - start;
        end = start+(dd[ii]+1)*(sublength / lengths[ii]);
        start = start+dd[ii]*(sublength / lengths[ii]);
      }
    }
    return result;
  }
  
  Subarray sub() {
    Subarray result;
    result.rarray = &this;
    result.dims = this.dims;
    result.lengths = this.lengths;
    return result;
  }
  
  void opIndexAssign(double val, long[] dd ...) {
    enforce(dd.length == dims, "Wrong number of dimensions on RArray");
    long start = 0;
    long end = length;
    foreach(_ii; 0..dims) {
      long ii = (dims - 1) - _ii;
      if (ii == 0) {
        ptr[start+dd[ii]] = val;
      } else {
        long sublength = end - start;
        end = start+(dd[ii]+1)*(sublength / lengths[ii]);
        start = start+dd[ii]*(sublength / lengths[ii]);
      }
    }
  }
  
  void opAssign(T)(T v) {
    enforce(this.length == v.length, "Dimensions of RArray do not match what it is filled with");
    foreach(ii; 0..this.length) {
      ptr[ii] = v[ii];
    }
  }
  
  void opAssign(double a) {
    foreach(ii; 0..this.length) {
      ptr[ii] = a;
    }
  }
  
  void opAssign(Matrix m) {
    enforce(this.length == m.rows*m.cols, "Number of elements does not match");
    foreach(ii; 0..this.length) {
      ptr[ii] = m.ptr[ii];
    }
  }
  
  long opDollar(int dim)() {
    return lengths[dim];
  }
}

struct Subarray {
  RArray * rarray;
  long dims;
  long[] lengths;
  
  string opSlice(long dim)(long begin, long end) {
    return to!string(begin+1) ~ ":" ~ to!string(end);
  }

  /* I don't know of any way to do this using opIndex inside RArray without overriding
   * the opIndex above, in which case you lose the ability to work with
   * scalar elements directly - a huge efficiency problem. */
  RArray opIndex(...) {
    enforce(_arguments.length == rarray.dims, "Wrong number of index arguments");
    import core.vararg;
    /* Migration step 4: the subscript call is built with callR and
     * the array object is passed directly; no name is bound. Index
     * values become R doubles, matching the old numeric literals.
     * The if/else chain is also fixed - the original had a plain
     * `if` before the int branch, so long arguments fell through to
     * the else and always threw (pre-existing bug). */
    NamedArg[] args;
    args ~= arg("", rarray.data);
    foreach(dim; 0.._arguments.length) {
      if (_arguments[dim] == typeid(long)) {
        args ~= arg("", va_arg!(long)(_argptr)+1);
      } else if (_arguments[dim] == typeid(int)) {
        args ~= arg("", cast(double)(va_arg!(int)(_argptr)+1));
      } else if (_arguments[dim] == typeid(string)) {
        args ~= arg("", rawCode(va_arg!(string)(_argptr)));
      } else if (_arguments[dim] == typeid(AllElements)) {
        args ~= arg("", rawCode("1:" ~ lengths[dim].to!string));
      } else {
        enforce(false, "Index argument needs to be type long, int, string, or AllElements");
      }
    }
    auto result = RArray(callR("[", args));
    /* The old code initialized the result's dims/lengths from
     * dim() of the PARENT array, which is wrong for sliced results,
     * and never set result.length at all (pre-existing bugs, fixed
     * here). dims/lengths now come from the result object itself;
     * a dropped-to-vector result has no dim, so treat it as 1-d. */
    auto dm = callR("dim", arg("", result.data));
    if (Rf_isNull(dm.x)) {
      result.dims = 1;
      result.lengths = [callR("length", arg("", result.data)).as!long];
    } else {
      auto v = IntVector(dm);
      result.dims = v.rows;
      foreach(ii; 0..v.rows) {
        result.lengths ~= v.ptr[ii];
      }
    }
    result.length = 1;
    foreach(l; result.lengths) {
      result.length *= l;
    }
    return result;
  }
  
  void opIndexAssign(T)(T obj, ...) {
    enforce(_arguments.length == dims, "Wrong number of index arguments " ~ _arguments.length.to!string);
    import core.vararg;
    NamedArg[] args;
    args ~= arg("", rarray.data);
    foreach(dim; 0.._arguments.length) {
      if (_arguments[dim] == typeid(long)) {
        args ~= arg("", va_arg!(long)(_argptr)+1);
      } else if (_arguments[dim] == typeid(int)) {
        args ~= arg("", cast(double)(va_arg!(int)(_argptr)+1));
      } else if (_arguments[dim] == typeid(string)) {
        args ~= arg("", rawCode(va_arg!(string)(_argptr)));
      } else if (_arguments[dim] == typeid(AllElements)) {
        args ~= arg("", rawCode("1:" ~ lengths[dim].to!string));
      } else {
        enforce(false, "Index argument needs to be type long, int, string, or AllElements");
      }
    }
    args ~= arg("value", obj);
    /* Migration step 4: the replacement result is captured
     * directly instead of re-reading through a bound name. The
     * cached pointer is refreshed because R may have moved the
     * object. */
    auto result = callR("[<-", args);
    rarray.data.reset(result.x);
    rarray.ptr = REAL(rarray.data.x);
  }
}
