typedef struct { char name[32]; int id; double gpa; } Student;
int sid(Student s) { return s.id; }
int alias(int *i, float *f) { *i = 1; *f = 2.0f; return *i; }
