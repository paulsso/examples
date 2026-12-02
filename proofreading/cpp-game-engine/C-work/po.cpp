template <typename T> static T my_clamp(T v, T lo, T hi) { return v < lo ? lo : v > hi ? hi : v; }
template <typename T> T my_clamp(T v, int lo, int hi) { return v; }
int main() { return my_clamp(5, 0, 1); }
