#include "HyperbolicOperator.h"
#include <omp.h> 


HyperbolicOperator::HyperbolicOperator(Mesh& msh, const Components& comp) :phases(comp),
                                                                           muscl(msh.Cells.size()),
                                                                           rieamn(msh.Faces.size()),
                                                                           mesh(msh){}


void HyperbolicOperator::GodunovStep(double dt)
{
    
    int N = mesh.Cells.size();
    unsigned int face_dirs[2];
    double h;
    unsigned int k;
        
   
    face_dirs[0] = 0; face_dirs[1] = 1;
    h = dx; k = 0;
    

    const std::vector<StateU>& flux = rieamn.getFlux();

    #pragma omp parallel for schedule(static)
    for(int i = 0; i < N; ++i)
    {
        StateW& W = mesh.Cells[i].W;
        StateU U_prev(W, phases);
        StateU U_new;
        double UI = f_UI(W);
        double PI = f_PI(W); 
        double da_1 = muscl.getW_R()[i].a1 - muscl.getW_L()[i].a1;
       
       /*double a1_face_R = (UI >= 0) ? muscl.getW_R()[i].a1 
                              : muscl.getW_L()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].Right_ID].a1;
double a1_face_L = (UI >= 0) ? muscl.getW_R()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].Left_ID].a1 
                              : muscl.getW_L()[i].a1;
double da_1 = a1_face_R - a1_face_L;*/

        unsigned int face_L = mesh.Cells[i].faces_ID[face_dirs[0]] - k;
        unsigned int face_R = mesh.Cells[i].faces_ID[face_dirs[1]] - k;

        
        double UI_L = (UI >= 0) ? f_UI(muscl.getW_R()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].Left_ID])
                              : f_UI(muscl.getW_L()[i]);
        double PI_L = (UI >= 0) ? f_PI(muscl.getW_R()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].Left_ID])
                              : f_PI(muscl.getW_L()[i]);
        double UI_R = (UI >= 0) ? f_UI(muscl.getW_R()[i]) 
                              : f_UI(muscl.getW_L()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].Right_ID]);
        double PI_R = (UI >= 0) ? f_PI(muscl.getW_R()[i]) 
                              : f_PI(muscl.getW_L()[mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].Right_ID]);

        //PI = PI_R - PI_R;



        U_new[0] = U_prev[0] - (dt/h) * (flux[face_R][0] - flux[face_L][0]);
        U_new[1] = U_prev[1] - (dt/h) * ((flux[face_R][1] - flux[face_L][1]) - da_1 * PI);           
        U_new[2] = U_prev[2] - (dt/h) * ((flux[face_R][2] - flux[face_L][2]) - da_1 * PI * UI);

        U_new[3] = U_prev[3] - (dt/h) * (flux[face_R][3] - flux[face_L][3]);
        U_new[4] = U_prev[4] - (dt/h) * ((flux[face_R][4] - flux[face_L][4]) + da_1 * PI);   
        U_new[5] = U_prev[5] - (dt/h) * ((flux[face_R][5] - flux[face_L][5]) + da_1 * PI * UI);

        
        
        

        double a1_new = W.a1 - UI * (dt/h) * da_1;
        
        double a2_new = 1.0 - a1_new;

        W.a1 = a1_new;

        if (W.a1 > 1.0)
            std::cout<<"!!!!!!!!!!!!!!!!!!!!!!!!! \n";
    
        W.ro1 = U_new[0] / a1_new;
        W.u1 = U_new[1] / U_new[0];
        
        double E1_new = U_new[2] / U_new[0];
        double e1_new = E1_new - 0.5 * (W.u1 * W.u1 );
        W.P1 = P_ro_e(W.ro1, e1_new, phases.p1);

        W.ro2 = U_new[3] / a2_new;
        W.u2 = U_new[4] / U_new[3];
        
        double E2_new = U_new[5] / U_new[3];
        double e2_new = E2_new - 0.5 * (W.u2 * W.u2 );
        W.P2 = P_ro_e(W.ro2, e2_new, phases.p2);
    }
}
   
void HyperbolicOperator::HyperbolicStep(double dt)
{
    muscl.MUSCL_Operator(mesh, dt, phases);
    rieamn.HLLC(mesh, muscl.getW_L(), muscl.getW_R(), phases);
    GodunovStep( dt);   
} 




