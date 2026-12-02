template <typename T> static T my_clamp(T v, T lo, T hi) { if (v < lo) return lo; if (v > hi) return hi; return v; }
int (*p)(int,int,int) = &my_clamp<int>;
