#!/usr/bin/env python3
"""Prototype generator: R package metadata (JSON from tools/introspect.R)
-> D module of wrappers for cran.<pkg>.

Usage:
  python3 gencran.py <metadata.json> [--module NAME] [--style struct|function]
                      [--out FILE]

Styles:
  struct   - DEFAULT (chosen design). One struct per R function; fields
             are the formals and .send() ships the call to R:
               auto est = VAR(y: returns, p: 2, ic: "AIC").send;
             Call specs are reusable values: set fields, send again.
  function - alternative, retained for possible future use. One D
             function per R function with named parameters
             (D 2.108+ named arguments):
               auto est = VAR(y: returns, p: 2, ic: "AIC");
             Required arguments are checked at COMPILE time.

Why the parameter types look the way they do (verified empirically with
LDC 1.39 / D 2.109):
- D does NOT use constructors for implicit conversions except in variable
  initialization, so wrapper types with converting constructors (OptArg
  style) cannot be used as parameter/field types at call sites.
- alias this conversions (Vector/Matrix/... -> RData) work in EVERY
  context: variable init, positional/named arguments, struct literals,
  assignment. So data arguments are typed RData; a null-data RData means
  "unset" and is omitted from the call.
- Standard conversions (int -> double, bool -> int, ...) work everywhere,
  so scalar arguments use plain scalar types with a sentinel default
  that means "unset, let R apply its default":
    double  -> double.nan     (numeric formals)
    string  -> null           (string formals, incl. c("a","b") choices)
    int     -> -1             (logical formals; forwarded as R logical)
- R's "..." formal becomes a NamedArg[] dots parameter/field.
- No-default ("required") formals are typed RData and OMITTED when
  unset, letting R apply its own semantics: many R functions have
  no-default formals that are optional in practice (the body uses
  missing(), e.g. lm's data/subset/weights, pdf's width), so D-side
  enforcement would be stricter than R. Truly missing required
  arguments still fail - R raises "argument is missing" and callR
  turns that into a catchable Exception. Required SCALAR arguments
  (e.g. rnorm's n) have no implicit conversion to RData; pass them
  through betterr.rcall.rwrap:  rnorm(n: rwrap(100)).
- Generated bodies forward arguments through arg(), which converts
  explicitly - SumType's template constructor cannot convert implicitly
  either, so NamedArg("p", p) directly would not compile.

Name mangling (deterministic): dots become camelCase (lag.max ->
lagMax), a trailing dot becomes an underscore (vcov. -> vcov_), D
keywords/reserved names get underscores appended, collisions get _2,
_3, ... Original R names are always preserved in the generated call.
"""

import argparse
import json
import re
import sys

D_RESERVED = set("""
abstract alias align asm assert auto body bool break byte case cast catch cdouble
cent cfloat char class const continue creal dchar debug default delegate delete
deprecated do double else enum export extern false final finally float for foreach
foreach_reverse function goto if ifloat immutable import in inout int interface
invariant ireal is lazy long macro mixin module new nothrow null out override package
pragma private protected public real ref return scope shared short static struct super
switch synchronized template this throw true try typeid typeof ubyte ucent uint ulong
union ushort version void wchar while with __gshared __traits __vector __parameters
__FILE__ __LINE__ __MODULE__ __FUNCTION__ __PRETTY_FUNCTION__ __FILE_FULL_PATH__
string wstring dstring size_t ptrdiff_t hash_t
""".split())

# Names the generated module itself uses; fields/parameters may not take these.
GEN_RESERVED = {
    "send", "dots", "args", "OptArg", "NamedArg", "RArgValue", "RData", "Robj",
    "RawCode", "callR", "arg", "rawCode", "rwrap", "enforce", "isNaN",
}


def is_ident(s):
    return re.match(r"^[A-Za-z_][A-Za-z0-9_]*$", s) is not None


def mangle(name, used):
    """Map an R identifier to a unique D identifier, deterministically."""
    parts = name.split(".")
    while parts and parts[0] == "":
        parts.pop(0)                      # leading dots: .foo -> foo
    trailing_dot = bool(parts) and parts[-1] == ""
    if trailing_dot:
        parts.pop()                       # vcov. -> vcov_
    out = ""
    for i, p in enumerate(parts):
        p = re.sub(r"[^A-Za-z0-9_]", "_", p)
        out += p if i == 0 else p[:1].upper() + p[1:]
    if trailing_dot:
        out += "_"
    if not out:
        out = "_"
    if out[0].isdigit():
        out = "_" + out
    cand = out
    while cand in D_RESERVED or cand in GEN_RESERVED:
        cand += "_"
    base = cand
    k = 2
    while cand in used or not is_ident(cand):
        cand = "%s_%d" % (base, k)
        k += 1
    used.add(cand)
    return cand


NUM_RE = re.compile(r"^-?\d+(\.\d+)?([eE][+-]?\d+)?L?$")
STR_RE = re.compile(r'^(?:"(?:[^"\\]|\\.)*"|\'(?:[^\'\\]|\\.)*\')$', re.S)


def split_top_level(s):
    """Split a c(...) argument list on top-level commas."""
    parts, depth, cur, q = [], 0, "", None
    for ch in s:
        if q:
            cur += ch
            if ch == q:
                q = None
        elif ch in "\"'":
            q = ch
            cur += ch
        elif ch == "(":
            depth += 1
            cur += ch
        elif ch == ")":
            depth -= 1
            cur += ch
        elif ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    if cur.strip():
        parts.append(cur)
    return [p.strip() for p in parts]


def infer(default, has_default):
    """Infer the D field/parameter kind for an R formal.

    Returns (kind, comment) where kind is one of:
      required  - RData, enforced
      rdata     - RData, null data means omit
      double    - double, NaN means omit
      string    - string, null means omit
      logical   - int, -1 means omit, forwarded as R logical
    """
    if not has_default:
        return ("required", "required")
    d = default.strip()
    if d == "NULL":
        return ("rdata", "NULL")
    if d in ("TRUE", "FALSE", "T", "F"):
        return ("logical", d)
    if NUM_RE.match(d):
        return ("double", d)
    if STR_RE.match(d):
        return ("string", d)
    m = re.match(r"^c\((.*)\)$", d, re.S)
    if m:
        elems = split_top_level(m.group(1))
        if elems and all(STR_RE.match(e) for e in elems):
            return ("string", d)
        if elems and all(NUM_RE.match(e) for e in elems):
            return ("double", d)
    return ("rdata", d)


DECL = {
    # kind -> (struct field decl, function param decl, guard, forward)
    # "required" (no R default) behaves like "rdata": an unset field is
    # OMITTED from the call and R applies its own semantics. Many R
    # functions have no-default formals that are optional in practice
    # (the body uses missing(), e.g. lm's data/subset/weights or pdf's
    # width), so D-side enforcement would be stricter than R. Truly
    # missing required arguments still fail: R raises "argument is
    # missing" and callR turns that into a catchable Exception.
    "required": ("RData %s;", "RData %s = RData.init",
                 "if (%s.data !is null) ", 'arg("%s", %s)'),
    "rdata":    ("RData %s;", "RData %s = RData.init",
                 "if (%s.data !is null) ", 'arg("%s", %s)'),
    "double":   ("double %s = double.nan;", "double %s = double.nan",
                 "if (!isNaN(%s)) ", 'arg("%s", %s)'),
    "string":   ("string %s = null;", "string %s = null",
                 "if (%s !is null) ", 'arg("%s", %s)'),
    "logical":  ("int %s = -1;", "int %s = -1",
                 "if (%s != -1) ", 'arg("%s", %s != 0)'),
}


def gen_body(pkg, fn_name, params, indent):
    """params: list of (dname, rname, kind)."""
    L = [indent + "NamedArg[] args;"]
    for dname, rname, kind in params:
        if kind == "dots":
            L.append(indent + "args ~= dots;")
        else:
            guard, forward = DECL[kind][2], DECL[kind][3]
            L.append(indent + (guard % dname) + "args ~= " + (forward % (rname, dname)) + ";")
    return L


def gen_struct(pkg, fn, used_names):
    struct_name = mangle(fn["name"], used_names)
    used_fields = set()
    params = []
    field_lines = []
    for a in fn["args"]:
        if a["name"] == "...":
            params.append(("dots", "...", "dots"))
            field_lines.append("  NamedArg[] dots;  // R: ... (extra named arguments)")
            continue
        kind, default = infer(a["default"], a["has_default"])
        dname = mangle(a["name"], used_fields)
        params.append((dname, a["name"], kind))
        comment = "// R: %s" % a["name"]
        comment += " (required)" if kind == "required" else " = %s" % default
        if dname != a["name"]:
            comment += "  [mangled]"
        field_lines.append("  " + (DECL[kind][0] % dname) + "  " + comment)

    L = ["/* R: %s::%s */" % (pkg, fn["name"]), "struct %s {" % struct_name]
    L.extend(field_lines)
    if field_lines:
        L.append("")
    L.append("  RData send() {")
    L.extend(gen_body(pkg, fn["name"], params, "    "))
    L.append('    return callR("%s::%s", args);' % (pkg, fn["name"]))
    L.append("  }")
    L.append("}")
    return "\n".join(L), struct_name


def gen_function(pkg, fn, used_names):
    fname = mangle(fn["name"], used_names)
    used_params = set()
    params = []
    param_decls = []   # (decl, comment)
    for a in fn["args"]:
        if a["name"] == "...":
            params.append(("dots", "...", "dots"))
            param_decls.append(("NamedArg[] dots = null", "R: ..."))
            continue
        kind, default = infer(a["default"], a["has_default"])
        dname = mangle(a["name"], used_params)
        params.append((dname, a["name"], kind))
        decl = DECL[kind][1] % dname
        comment = "required" if kind == "required" else "R default: %s" % default
        if dname != a["name"]:
            comment += " [R name: %s]" % a["name"]
        param_decls.append((decl, comment))

    L = ["/* R: %s::%s */" % (pkg, fn["name"])]
    L.append("RData %s(" % fname)
    for i, (decl, comment) in enumerate(param_decls):
        sep = "," if i < len(param_decls) - 1 else ""
        L.append("    %s%s  // %s" % (decl, sep, comment))
    L.append(") {")
    L.extend(gen_body(pkg, fn["name"], params, "  "))
    L.append('  return callR("%s::%s", args);' % (pkg, fn["name"]))
    L.append("}")
    return "\n".join(L), fname


def emit_module(module, pkg, version, functions, style="struct",
                used_names=None, gen_line=None, regen_lines=None):
    """Return the text of a D module wrapping `functions` (metadata dicts
    as produced by tools/introspect.R).

    module      D module name, e.g. "cran.vars" or "base.base.math"
    gen_line    first header-comment line (after "/* "); a default is
                constructed from pkg/version if not given
    regen_lines list of regeneration instructions for the header comment
    used_names  set of D names already taken (shared across modules of
                one package to avoid cross-file collisions); a fresh
                set is created if not given
    """
    if used_names is None:
        used_names = set()

    # Skip functions whose argument list could not be determined.
    usable = []
    for fn in functions:
        if fn.get("args_source") == "none":
            sys.stderr.write("warning: %s::%s skipped (formals unknown)\n"
                             % (pkg, fn["name"]))
            continue
        usable.append(fn)

    needs_math = any(
        infer(a["default"], a["has_default"])[0] == "double"
        for fn in usable for a in fn["args"] if a["name"] != "...")

    out = []
    out.append("module %s;" % module)
    out.append("")
    if gen_line is None:
        gen_line = "GENERATED from %s %s (%d functions)." % (
            pkg, version, len(usable))
    out.append("/* " + gen_line)
    out.append(" * Do not edit by hand. Regenerate with:")
    for line in (regen_lines or []):
        out.append(" *   " + line)
    out.append(" *")
    out.append(" * Sentinel defaults mean 'unset, let R apply its default':")
    out.append(" *   double.nan (numeric), null (string), -1 (logical),")
    out.append(" *   null-data RData (data arguments).")
    out.append(" */")
    out.append("")
    out.append("import betterr.rcall, betterr.rdata;")
    if needs_math:
        out.append("import std.math : isNaN;")
    out.append("")

    mangled = []
    for fn in usable:
        if style == "struct":
            code, name = gen_struct(pkg, fn, used_names)
        else:
            code, name = gen_function(pkg, fn, used_names)
        if name != fn["name"]:
            mangled.append("  %s -> %s" % (fn["name"], name))
        out.append(code)
        out.append("")

    if mangled:
        out.append("/* Mangled names:")
        out.extend(mangled)
        out.append("*/")

    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("metadata")
    ap.add_argument("--module", default=None,
                    help="D module name (default: cran.<package>)")
    ap.add_argument("--style", choices=["struct", "function"], default="struct")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    with open(args.metadata) as f:
        meta = json.load(f)
    pkg = meta["package"]
    module = args.module or ("cran." + pkg)

    text = emit_module(
        module, pkg, meta["version"], meta["functions"], style=args.style,
        gen_line="GENERATED by tools/gencran.py from %s %s (%d functions)."
                 % (pkg, meta["version"], len(meta["functions"])),
        regen_lines=["Rscript tools/introspect.R %s <meta.json>" % pkg,
                     "python3 tools/gencran.py <meta.json> --module %s --style %s"
                     % (module, args.style)])

    if args.out:
        with open(args.out, "w") as f:
            f.write(text)
        sys.stderr.write("wrote %s\n" % args.out)
    else:
        print(text)


if __name__ == "__main__":
    main()
