#pragma once

#include <iostream>
#include <vector>
#include <algorithm>

#include "../States/StateW.h"
#include "../States/StateU.h"
#include "../Face/Face.h"
#include "../Cell/Cell.h"
#include "../Mesh/Mesh.h"
#include "../Components/Components.h"
#include "../EOS/EOS.h"
#include "../Constants/Initial_Conditions.h"

class RiemanSolver{

private:

    std::vector<StateU> Flux;


public:

    RiemanSolver(unsigned int N);
    void HLLC(const Mesh& mesh, const std::vector<StateW>& WL_in, const std::vector<StateW>& WR_in,
                const Components& phases);
    void HLLC_split(const Mesh& mesh, const std::vector<StateW>& WL_in, const std::vector<StateW>& WR_in,
                const Components& phases);
    const std::vector<StateU>& getFlux() const {return Flux;};

};