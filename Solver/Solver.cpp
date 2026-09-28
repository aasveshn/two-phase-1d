#include "Solver.h"

Solver::Solver(Mesh& msh):mesh(msh),
                          phases(Phase(gamma_water_vapor,
                                       P0_water_vapor,
                                       Cv_water_vapor,
                                       Cp_water_vapor,
                                       q_water_vapor,
                                       qs_water_vapor),
                                 Phase(gamma_water_liquid,
                                       P0_water_liquid,
                                       Cv_water_liquid,
                                       Cp_water_liquid,
                                       q_water_liquid,
                                       qs_water_liquid)), 
                           HyperbolicOp(msh, phases),
                           RelaxationOp(msh, phases){}

double Solver::compute_dt()
{
    double MaxValue = -1.0; 
    double h = dx;

    for (size_t i = 0; i < mesh.Cells.size(); ++i)
    {
        const StateW& W = mesh.Cells[i].W;
        
        double C1 = f_C(W.P1, W.ro1, phases.p1);
        double C2 = f_C(W.P2, W.ro2, phases.p2);
        
        double UIx = f_UI(W);
             
        double cellMax = std::max({
            
            std::abs(UIx),              
            std::abs(W.u1 - C1),       
            std::abs(W.u1),             
            std::abs(W.u1),             
            std::abs(W.u1 + C1),       
            std::abs(W.u2 - C2),      
            std::abs(W.u2),            
            std::abs(W.u2),             
            std::abs(W.u2 + C2),        
      
        });

        if (cellMax > MaxValue) MaxValue = cellMax;
    }

    return CFL * h / MaxValue;
}

void Solver::Solve()
{
    //Делегировать запись в файлы в отедльный метод
    double time = 0.0;
    double dt = 1e-10;
    int step = 0;

    std::ofstream f_a1("output/a1.txt");
    std::ofstream f_ro1("output/ro1.txt");
    std::ofstream f_u1("output/u1.txt");
    std::ofstream f_P1("output/P1.txt");
    std::ofstream f_ro2("output/ro2.txt");
    std::ofstream f_u2("output/u2.txt");
    std::ofstream f_P2("output/P2.txt");
    std::ofstream f_T1("output/T1.txt");
    std::ofstream f_T2("output/T2.txt");
    std::ofstream f_C1("output/C1.txt");
    std::ofstream f_C2("output/C2.txt");
    std::ofstream f_e1("output/e1.txt");
    std::ofstream f_e2("output/e2.txt");

   

    int output_index = 0;
    double prev_time;

    for (const auto& cell : mesh.Cells) {
        double T1 = T_ro_P(cell.W.ro1, cell.W.P1, phases.p1);
        double T2 = T_ro_P(cell.W.ro2, cell.W.P2, phases.p2);
        double C1 = f_C(cell.W.P1, cell.W.ro1, phases.p1);
        double C2 = f_C(cell.W.P2, cell.W.ro2, phases.p2);
         double e1 = e_P_ro(cell.W.P1, cell.W.ro1, phases.p1);
        double e2 = e_P_ro(cell.W.P2, cell.W.ro2, phases.p2);
        f_a1  << cell.W.a1  << " ";
        f_ro1 << cell.W.ro1 << " ";
        f_u1  << cell.W.u1  << " ";
        f_P1  << cell.W.P1  << " ";
        f_ro2 << cell.W.ro2 << " ";
        f_u2  << cell.W.u2  << " ";
        f_P2  << cell.W.P2  << " ";
        f_T1 << T1 <<" ";
        f_T2 << T2 <<" ";
        f_C1 << C1 <<" ";
        f_C2 << C2 <<" ";
        f_e1 << e1 <<" ";
        f_e2 << e2 <<" ";
    }

    f_a1  <<  "\n";
        f_ro1 <<  "\n";
        f_u1  << "\n";
        f_P1  <<  "\n";
        f_ro2 << "\n";
        f_u2  <<  "\n";
        f_P2   << "\n";
        f_T1 <<" \n";
        f_T2 <<" \n";
        f_C1 <<" \n";
        f_C2 <<" \n";
        f_e1 <<" \n";
        f_e2 <<" \n";

     if (!f_a1.is_open()) {
        std::cerr << "Error opening output files!" << std::endl;
        return;
    }

    //double A0 = S_P_T(mesh.Cells[0].W.P1, T_ro_P(mesh.Cells[0].W.ro1, mesh.Cells[0].W.P1, phases.p1), phases.p1);
    //double A1 = S_P_T(mesh.Cells[0].W.P1, T_ro_P(mesh.Cells[0].W.ro1, mesh.Cells[0].W.P1, phases.p1), phases.p1);



    

    while(time < t_end)
    {
       
       //if(step % 2 == 0){
       //{RelaxationOp.Relax2();
        //RelaxationOp.Relax2();
        
        // GU Left
        /*
        mesh.Cells[0].W.u2 = 10;
        mesh.Cells[0].W.u1 = 0;
        mesh.Cells[0].W.a1 = 0.2;
        mesh.Cells[0].W.P1 = mesh.Cells[0].W.P2 = mesh.Cells[1].W.P1;
        mesh.Cells[0].W.ro1 = 1;
        mesh.Cells[0].W.ro2 = 1000;
        //Gu Right
        mesh.Cells[mesh.Cells.size()-1].W.u2 = mesh.Cells[mesh.Cells.size()-2].W.u2;
        mesh.Cells[mesh.Cells.size()-1].W.u1 = mesh.Cells[mesh.Cells.size()-2].W.u1;
        mesh.Cells[mesh.Cells.size()-1].W.a1 = mesh.Cells[mesh.Cells.size()-2].W.a1;
        mesh.Cells[mesh.Cells.size()-1].W.P1 = mesh.Cells[mesh.Cells.size()-1].W.P2 = 100000;
        
        mesh.Cells[mesh.Cells.size()-1].W.ro1 = mesh.Cells[mesh.Cells.size()-2].W.ro1;
        mesh.Cells[mesh.Cells.size()-1].W.ro2 = mesh.Cells[mesh.Cells.size()-2].W.ro2;*/
  
        HyperbolicOp.HyperbolicStep(dt);





        
        //RelaxationOp.Relax2();
        

    //}
        /*else
        {

                 RelaxationOp.Relax2();
            HyperbolicOp.HyperbolicStep(dt*0.5);
          RelaxationOp.Relax2();
           
            
           
        }*/
        prev_time = time;
        time += dt;

  
        for (const auto& cell : mesh.Cells) {
        double T1 = T_ro_P(cell.W.ro1, cell.W.P1, phases.p1);
        double T2 = T_ro_P(cell.W.ro2, cell.W.P2, phases.p2);
        double C1 = f_C(cell.W.P1, cell.W.ro1, phases.p1);
        double C2 = f_C(cell.W.P2, cell.W.ro2, phases.p2);
          double e1 = e_P_ro(cell.W.P1, cell.W.ro1, phases.p1);
        double e2 = e_P_ro(cell.W.P2, cell.W.ro2, phases.p2);
        f_a1  << cell.W.a1  << " ";
        f_ro1 << cell.W.ro1 << " ";
        f_u1  << cell.W.u1  << " ";
       
        f_P1  << cell.W.P1  << " ";
        f_ro2 << cell.W.ro2 << " ";
        f_u2  << cell.W.u2  << " ";
       
        f_P2  << cell.W.P2  << " ";
        f_T1 << T1 <<" ";
        f_T2 << T2 <<" ";
         f_C1 << C1 <<" ";
        f_C2 <<C2 <<" ";
        f_e1 << e1 <<" ";
        f_e2 << e2 <<" ";
   }

    f_a1  <<  "\n";
        f_ro1 <<  "\n";
        f_u1  << "\n";
        
        f_P1  <<  "\n";
        f_ro2 << "\n";
        f_u2  <<  "\n";
        
        f_P2   << "\n";
        f_T1  <<  "\n";
        f_T2   << "\n";
        f_C1 <<" \n";
        f_C2 <<" \n";
        f_e1 <<" \n";
        f_e2 <<" \n";

           // output_index++;
//}

        dt = compute_dt();
        ++step;
        
        std::cout<<time<<" "<<step<<"\n";
        if(time + dt > t_end)
            dt = t_end - time;
        //if(step == 5) 
          //  break;
    
    }


     for (const auto& cell : mesh.Cells) {
        double T1 = T_ro_P(cell.W.ro1, cell.W.P1, phases.p1);
        double T2 = T_ro_P(cell.W.ro2, cell.W.P2, phases.p2);
        double C1 = f_C(cell.W.P1, cell.W.ro1, phases.p1);
        double C2 = f_C(cell.W.P2, cell.W.ro2, phases.p2);
          double e1 = e_P_ro(cell.W.P1, cell.W.ro1, phases.p1);
        double e2 = e_P_ro(cell.W.P2, cell.W.ro2, phases.p2);
        f_a1  << cell.W.a1  << " ";
        f_ro1 << cell.W.ro1 << " ";
        f_u1  << cell.W.u1  << " ";
       
        f_P1  << cell.W.P1  << " ";
        f_ro2 << cell.W.ro2 << " ";
        f_u2  << cell.W.u2  << " ";
        
        f_P2  << cell.W.P2  << " ";
        f_T1 << T1 <<" ";
        f_T2 << T2 <<" ";
         f_C1 << C1 <<" ";
        f_C2 <<C2 <<" ";
        f_e1 << e1 <<" ";
        f_e2 << e2 <<" ";
    }

    f_a1  <<  "\n";
        f_ro1 <<  "\n";
        f_u1  << "\n";
        
        f_P1  <<  "\n";
        f_ro2 << "\n";
        f_u2  <<  "\n";
       
        f_P2   << "\n";
        f_T1  <<  "\n";
        f_T2   << "\n";
        f_C1 <<" \n";
        f_C2 <<" \n";
        f_e1 <<" \n";
        f_e2 <<" \n";


    f_a1.close(); f_ro1.close(); f_u1.close();  f_P1.close();
    f_ro2.close(); f_u2.close();  f_P2.close(); f_T1.close(); f_T2.close();
    f_C1.close(); f_C2.close(); f_e1.close(); f_e2.close();

}

const Components& Solver::getPhases()
{
    return phases;
}