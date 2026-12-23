module betterr.list;

import betterr.r, betterr.rcall;
import betterr.rdata, betterr.vector;
import std.conv, std.exception, std.stdio, std.string;

struct List {
  RData data;
  alias data this;
  
  this(string code) {
    data = RData(code);
  }
  
  /* View constructor: shares the payload with x (migration step 3,
   * see docs/rdata-redesign.md). */
  this(List x) {
    data = x.data;
  }
  
  this(long n) {
    this("vector('list', " ~ n.to!string ~ ")");
  }
  
  /* Duplicates the object (copy semantics, as before) but without
   * binding a name: RData preserves the duplicate (migration step 3). */
  this(Robj obj) {
    enforce(Rf_isVectorList(obj), "Cannot construct List with anything other than an R list");
    data = RData(Rf_duplicate(obj));
  }
  
  /* View constructor: shares the payload with rd (migration step 3,
   * see docs/rdata-redesign.md). Use this(Robj) explicitly when a
   * duplicate is wanted. */
  this(RData rd) {
    data = rd;
  }
  
  /* This has to return RData because there is no way to know the type
   * You'll have to do a conversion yourself.
   * Calls go through callR, so no variable names are bound in R
   * (migration step 4). */
  RData opIndex(string n) {
    return callR("[[", [arg("", data), arg("", n)]);
  }
  
  RData opIndex(long ind) {
    return callR("[[", [arg("", data), arg("", cast(int)(ind+1))]);
  }
  
  List opIndex(string[] names) {
    auto result = List(names.length);
    foreach(name; names) {
      result[name] = this[name];
    }
    return result;
  }
  
  List opIndex(long[] indexes) {
    auto result = List(indexes.length);
    foreach(counter, index; indexes) {
      result[counter] = this[index];
    }
    return result;
  }    
  
  /* [[<- returns the modified list (R's copy-on-modify), which
   * reset() swaps in - the underlying Robj pointer can and probably
   * does change (migration step 4). Arithmetic values are passed as
   * doubles to preserve the old behavior, which interpolated them
   * into the R code as numeric literals. */
  void opIndexAssign(RData d, string n) {
    auto result = callR("[[<-", [arg("", data), arg("", n), arg("value", d)]);
    data.reset(result.x);
  }
  
  void opIndexAssign(T)(T x, string n) {
    static if (__traits(isArithmetic, T)) {
      auto result = callR("[[<-", [arg("", data), arg("", n), arg("value", cast(double) x)]);
      data.reset(result.x);
    } else {
      opIndexAssign(x.data, n);
    }
  }
  
  void opIndexAssign(bool v, string n) {
    auto result = callR("[[<-", [arg("", data), arg("", n), arg("value", v)]);
    data.reset(result.x);
  }
  
  void opIndexAssign(string s, string n) {
    auto result = callR("[[<-", [arg("", data), arg("", n), arg("value", s)]);
    data.reset(result.x);
  }
  
  void opIndexAssign(RData d, long ind) {
    auto result = callR("[[<-", [arg("", data), arg("", cast(int)(ind+1)), arg("value", d)]);
    data.reset(result.x);
  }
  
  /* One template for both arithmetic values and wrapper types
   * (Vector, Matrix, ...): the old file had three overlapping
   * (T, long) templates, which made arithmetic assignment with a
   * long index ambiguous (a pre-existing landmine). */
  void opIndexAssign(T)(T x, long ind) {
    static if (__traits(isArithmetic, T)) {
      auto result = callR("[[<-", [arg("", data), arg("", cast(int)(ind+1)), arg("value", cast(double) x)]);
      data.reset(result.x);
    } else {
      opIndexAssign(x.data, ind);
    }
  }

  void opIndexAssign(bool v, long ind) {
    auto result = callR("[[<-", [arg("", data), arg("", cast(int)(ind+1)), arg("value", v)]);
    data.reset(result.x);
  }
  
  void opIndexAssign(string s, long ind) {
    auto result = callR("[[<-", [arg("", data), arg("", cast(int)(ind+1)), arg("value", s)]);
    data.reset(result.x);
  }
  
  List opSlice(long i, long j) {
    return List(callR("[", [arg("", data), arg("", rawCode(to!string(i+1) ~ ":" ~ to!string(j)))]));
  }
  
  string[] names() {
    return stringArray(callR("names", arg("", data)).x);
  }
  
  int opDollar() {
    return data.x.length;
  }
  
  /* The old dup() evaluated x[], which is x itself in R - it was an
   * alias with an independent name binding, not a copy. The view
   * constructor preserves that aliasing (now with a shared payload).
   * Use List(data.x) for a real duplicate. */
  List dup() {
    return List(data);
  }
  
  void print(string msg="") {
    if (msg != "") { writeln(msg, ":"); }
    printR(data.x);
  }
}
