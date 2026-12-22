import betterr.r, betterr.rcall, betterr.vector;
import std.stdio;

void main() {
  startR();
  auto v = Vector([1.0, 2.0, 3.0, 4.0]);
  auto m = callR("mean", arg("x", v));
  writeln("mean of 1:4 = ", m.as!double);
  closeR();
}
