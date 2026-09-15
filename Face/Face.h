#pragma once

#include <iostream>

class Face{

public: 

    const unsigned int ID;
    const int Left_ID;
    const int Right_ID;
    const int type;
    // 0  - внутреняя
    // 1 - граница

    Face(unsigned int id, int L_ID, int R_ID, int Type);

};