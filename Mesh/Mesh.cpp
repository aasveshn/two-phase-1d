#include "Mesh.h"



Mesh::Mesh(size_t N)
{
    std::cout<<"Starting mesh initialization. \n";


    Cells.reserve(N);
    Faces.reserve(N + 1);
    
    unsigned int faces[2];
    for(unsigned int i = 0; i < N; ++i )
    {
        faces[0] = i;
        faces[1] = i+1;
        Cells.emplace_back(i, faces);
    }

    int type;

    for(unsigned int i = 0; i < N+1; ++i)
    {
        //(i == 0 || i == N) ? type = 1 : type = 0;
        //int left = i - 1;
        //Faces.emplace_back(i, left, i, type); ///
        if (i == 0)
            Faces.emplace_back(i, -1, i, 1); ///
        else if(i == N)
            Faces.emplace_back(i, (int)i-1, -1, 1); ///
        else
            Faces.emplace_back(i, (int)i-1, i, 0); ///
    }

    

    std::cout<<"Mesh initialization finished. \n";

}

//Необходима реализация
void Mesh::SetInitialCondidions()
{
    //unsigned int discontinuity = 937;
    unsigned int discontinuity = 375;
    StateW stateL(a1L0, ro1L0, u1L0, P1L0, ro2L0, u2L0, P2L0);
    StateW stateR(a1R0, ro1R0, u1R0, P1R0, ro2R0, u2R0, P2R0);
    for(
        auto& cell : Cells)
    {
        if(cell.ID < discontinuity )
            cell.W = stateL;
        else 
            cell.W = stateR;
    }
    
}