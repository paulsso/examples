template <typename T> T c2(T v, int lo, int hi) { return v < lo ? lo : v > hi ? hi : v; }
int main(){ return (int)c2(2.5, 1.5, 0.5); }
