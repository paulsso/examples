struct Res{ Res(const char*){} };
struct Reordered { Res texture; Res sound; Res shader;
 Reordered(): shader("shd"), sound("snd"), texture("tex") {} };
struct K { const int max_hp_; K(int m){ max_hp_ = m; } };
