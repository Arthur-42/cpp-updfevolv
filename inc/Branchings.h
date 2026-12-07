#ifndef BRANCHINGS_H
#define BRANCHINGS_H
#include "AlphaStrong.h"
#include "SudakovTables.h"
#include "UpdfGrid.h"

// holds the relevant data at each step of the evolution
struct parton
{
    double ktx;      // kt_x of the parton
    double kty;      // kt_y of the parton
    double x;        // current momentum fraction
    double weight;   // current full weight
    int flavour;     /* indicates the type of the particle : (+/-) for quarks/antiquarks; 
                        0: gluon; 1: down; 2: up; 3: strange; 4: charm; 5: bottom; 6: top; 
                        7: photon; 8: Z; 9: W+; 10: W-; 11: H */
};

// manages the evolution of one parton from starting to final scale
class Branchings
{
    private:
        /* data */
        // to hold the data of the current branching
        parton m_parton;
        // ordering scheme 
        int m_qordering;
        // internal variables
        double m_xmin;
        double m_xmax;
        double m_starting_scale;
        double m_max_scale2;
        double m_q0ord;
        double m_zmaxfixed;


        /* methods */
        // to generate the starting parton
        void start_the_chain(double (*starting_pdf)(double), int starting_flavour, 
                double kt0_min, double kt0_sigma); 

    public:
        /* methods */
        // construtor
        Branchings(double (*starting_pdf)(double), int qordering, double q0ord, double zmaxfixed, 
                double starting_scale, double max_scale, int starting_flavour, 
                double xmin, double xmax, double kt0_min, double kt0_sigma);    
        // to manage the evolution process              
        void evolution(UpfGrid& grids, SudakovTables& stables, AlphaStrong& alphas);        
};

#endif