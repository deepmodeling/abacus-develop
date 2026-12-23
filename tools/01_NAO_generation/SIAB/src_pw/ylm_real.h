#ifndef YLM_REAL_H
#define YLM_REAL_H

#include "../src_tools/matrix.h"
#include "../src_tools/realarray.h"
#include "../src_tools/vector3.h"
using namespace std;

void Ylm_Real(
    const int lmax2,
    const int ng,
    const Vector3<double> *g,
    matrix &ylm
);

#endif
