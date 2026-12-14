#include "MUSCL.h"
#include <omp.h> 

MUSCL::MUSCL(int N) : B(betta), W_L(N), W_R(N){};


constexpr double MUSCL::sign(double x) noexcept {
    return (x > 0.0) - (x < 0.0);
}


StateW MUSCL::slopLimiterDelux(const StateW& dL, const StateW& dR, const StateW& W,const Components& phases)
{
    StateW result;
    StateW dW;

    for(int i = 0; i < 7; ++i)
    {
        if(dR[i] > 0)
            dW[i] = std::max({0.0, 
                                  std::min(B*dL[i], dR[i]),
                                  std::min(dL[i], B*dR[i])});
        else
            dW[i] = std::min({0.0, 
                                  std::max(B*dL[i], dR[i]),
                                  std::max(dL[i], B*dR[i])});    
    }


    result.a1 = (0.5)*dW.a1;
    result.ro1 = W.ro1*std::max(-1.0, std::min(1.0, dW.ro1/(2.0*W.ro1)));
    result.u1 = sign(dW.u1)*std::sqrt(std::min(dW.u1*dW.u1/4.0,
                (W.P1)/((phases.p1.gamma - 1.0)*W.ro1*(1+2*std::pow((result.ro1/W.ro1),2)))));
   result.P1 = W.P1*std::max(-1.0, std::min(1.0,  dW.P1/(2.0*W.P1))); 
                result.ro2 = W.ro2*std::max(-1.0, std::min(1.0, dW.ro2/(2.0*W.ro2)));
    result.u2 = sign(dW.u2)*std::sqrt(std::min(dW.u2*dW.u2/4.0,
                (W.P2)/((phases.p2.gamma - 1.0)*W.ro2*(1+2*std::pow((result.ro2/W.ro2),2)))));
    
    result.P2 = W.P2*std::max(-1.0, std::min(1.0,  dW.P2/(2.0*W.P2))); 

    return result;
}


StateW MUSCL::slopLimiter1(const StateW& dL, const StateW& dR)
{
    StateW result;

    for(int i = 0; i < 7; ++i)
    {
        if(dR[i] > 0)
            result[i] = std::max({0.0, 
                                  std::min(B*dL[i], dR[i]),
                                  std::min(dL[i], B*dR[i])});
        else
            result[i] = std::min({0.0, 
                                  std::max(B*dL[i], dR[i]),
                                  std::max(dL[i], B*dR[i])});    
    }

    return result;
}


StateW MUSCL::slopLimiter2(const StateW& dL, const StateW& dR)
{
    StateW result;

    for(int i = 0; i < 7; ++i)
    {
        if(dR[i] > 0)
            result[i] = std::max({0.0, 
                                  std::min(B*dL[i], dR[i]),
                                  std::min(dL[i], B*dR[i])});
        else
            result[i] = std::min({0.0, 
                                  std::max(B*dL[i], dR[i]),
                                  std::max(dL[i], B*dR[i])});    
    }

    return result;
}



StateW MUSCL::A_prod_W(const StateW& W, const StateW& WL, const StateW& WR, const Components& phases)
{
    StateW result;
    StateW dW = WR - WL;

    double a1 = W.a1;
    double a2 = 1.0 - a1;

    double u1_n = W.u1;
    double u2_n =  W.u2;
    
    double UI = f_UI(W); 
    double PI = f_PI(W); 

    double CI1_sq = f_C2(PI, W.ro1, phases.p1); // c_I^2
    double CI2_sq = f_C2(PI, W.ro2, phases.p2);
    double C1_sq  = f_C2(W.P1, W.ro1, phases.p1); // c^2
    double C2_sq  = f_C2(W.P2, W.ro2, phases.p2);


    result[0] = UI * dW[0];
    result[1] = (W.ro1 * (u1_n - UI) / a1) * dW[0] + u1_n * dW[1] + W.ro1 * dW[2];
    result[2] = ((W.P1 - PI) / (a1 * W.ro1)) * dW[0] + u1_n * dW[2] + (1.0 / W.ro1) * dW[3];
    result[3] = (W.ro1 * CI1_sq * (u1_n - UI) / a1) * dW[0] + (W.ro1 * C1_sq) * dW[2] + u1_n * dW[3];
    result[4] = (-W.ro2 * (u2_n - UI) / a2) * dW[0] + u2_n * dW[4] + W.ro2 * dW[5];
    result[5] = (-(W.P2 - PI) / (a2 * W.ro2)) * dW[0] + u2_n * dW[5] + (1.0 / W.ro2) * dW[6];
    result[6] = (-W.ro2 * CI2_sq * (u2_n - UI) / a2) * dW[0] + (W.ro2 * C2_sq) * dW[5] + u2_n * dW[6];
    
    return result;

}




void MUSCL::MUSCL_Operator(const Mesh& mesh, double dt, const Components& phases)
{
    double h;
    unsigned int face_dirs[2];
    face_dirs[0] = 0;
    face_dirs[1] = 1;
    h = dx;
    int N = W_L.size();
   
    #pragma omp parallel for
    for(int i = 0; i < N; ++i)
    {
        unsigned R_id, L_id;
        StateW d_L, d_R, slope, AWprod, W;
        W = mesh.Cells[i].W;
       //std::cout<<"---"<<i<<"--- \n";
        if(mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].type != 0)
        {
            R_id = mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].Right_ID;
            d_L = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
           // std::cout<<"!!!"<<R_id<<"!!! \n";
            d_R = mesh.Cells[R_id].W - mesh.Cells[i].W;
           
        
        }
        else if(mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].type != 0)
        {
            L_id = mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].Left_ID;
            d_L = mesh.Cells[i].W - mesh.Cells[L_id].W;
            d_R = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

        }
        else
        {
            R_id = mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[1]]].Right_ID;
            L_id = mesh.Faces[mesh.Cells[i].faces_ID[face_dirs[0]]].Left_ID;
            d_L = mesh.Cells[i].W - mesh.Cells[L_id].W;
            d_R = mesh.Cells[R_id].W - mesh.Cells[i].W;
            
        }

        //slope = slopLimiter1(d_L, d_R);
        slope = slopLimiterDelux(d_L, d_R, W, phases);
        

        //W_L[i] = mesh.Cells[i].W - 0.5 * slope;
        //W_R[i] = mesh.Cells[i].W + 0.5 * slope;
        W_L[i] = mesh.Cells[i].W - slope;
        W_R[i] = mesh.Cells[i].W + slope;

        
        
        AWprod = A_prod_W(mesh.Cells[i].W, W_L[i], W_R[i], phases);

        //std::cout<<"---"<<W_L[i].a1<<"---";

        W_L[i] = W_L[i] - (0.5*dt/h) * AWprod;
        W_R[i] = W_R[i] - (0.5*dt/h) * AWprod;
         
    }

}

