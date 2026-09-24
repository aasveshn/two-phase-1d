#include "Cell.h"



Cell::Cell(unsigned int id,
           const unsigned int (&faces_id)[2])
           :ID(id),
           faces_ID{ faces_id[0], faces_id[1]}{}


Cell::Cell(const Cell& other) 
    : ID(other.ID), 
      faces_ID{other.faces_ID[0], other.faces_ID[1]},
      W(other.W){}

bool Cell::is_Interface()
{
  return W.a1 > 1e-4 && W.a1 < 1-1e-4;
  //return true;
}