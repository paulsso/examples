template <typename T> static T my_clamp(T value, T lo, T hi){ return value<lo?lo:value>hi?hi:value; }
template <typename T> T my_clamp(T v, int, int){ return v; }
int a = my_clamp(2.5,0,1);
int b = my_clamp(5,0,1);
