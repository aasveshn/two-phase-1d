#pragma once

#include <iostream>
#include <string>
#include <vector>
#include "../States/StateW.h"

class Cell{

public:

    const unsigned int  ID;
    //0 - левая
    //1 - правая
    const unsigned int faces_ID[2];
    

    StateW W;

    
    Cell(unsigned int ID, const unsigned int (&faces_id)[2]);
    Cell(const Cell& other);

    bool is_Interface();
    
};