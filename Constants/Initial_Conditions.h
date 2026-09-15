#pragma once
#include "Physics_Constants.h"


//const double PL0 = 4340000;
//const double PL0 = 1550000;
//const double PL0 = 2790000;
const double PL0 = 100000000;
const double a1L0 = 1e-6;
const double ro2L0 = 500;

const double TL0 = T_ro_P(ro2L0, PL0, Phase(gamma_water_liquid,
                                       P0_water_liquid,
                                       Cv_water_liquid,
                                       Cp_water_liquid,
                                       q_water_liquid,
                                       qs_water_liquid));
/*const double ro1L0 = ro_P_T(PL0, TL0, Phase(gamma_water_vapor,
                                       P0_water_vapor,
                                       Cv_water_vapor,
                                       Cp_water_vapor,
                                       q_water_vapor,
                                       qs_water_vapor));*/
const double ro1L0 = 2;
const double u1L0 = 0;
const double P1L0 = PL0;





const double u2L0 = 0;

const double P2L0 = PL0;

//const double TR0 = 300;
const double PR0  = 100000;

const double a1R0 = 1 - 1e-6;
//Почему то профиль решения очень сильно меняется и за eps 
const double ro1R0 = 2;
const double u1R0 = 0;



const double TR0 = T_ro_P(ro1R0, PR0, Phase(gamma_water_vapor,
                                       P0_water_vapor,
                                       Cv_water_vapor,
                                       Cp_water_vapor,
                                       q_water_vapor,
                                       qs_water_vapor));
/*const double ro2R0 = ro_P_T(PR0, TR0, Phase(gamma_water_liquid,
                                       P0_water_liquid,
                                       Cv_water_liquid,
                                       Cp_water_liquid,
                                       q_water_liquid,
                                       qs_water_liquid));*/
const double ro2R0 = 500;

const double P1R0 = PR0;

const double u2R0 = 0;

const double P2R0 = PR0;


