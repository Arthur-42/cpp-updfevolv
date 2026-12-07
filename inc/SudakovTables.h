#ifndef SUDAKOVTABLES_H
#define SUDAKOVTABLES_H
#include <array>

// number of grid points
#define tablelength 8192

class SudakovTables
{
    private:
        /* data */
        // order of computations
        int m_order;
        // ordering scheme 
        int m_qordering;
        // do we include photon, Z, W+/-, H branchings ?
        bool m_smbosons;
        // heavy quarks and bosons masses
        double m_charmmass;
        double m_bottommass;
        double m_topmass;
        double m_Wmass;  // for later integration of the non-QCD splittings
        double m_Zmass;
        double m_Hmass;
        // reference scale for dynamical z_max
        double m_q0ord;
        // z_max if fixed
        double m_zmaxfixed;
        // 
        double m_xmin;

        // list of the scales (squared) at which the grid is evaluated
        std::array<double, tablelength> m_scales2;
        // splitting functions integrated along z
        std::array<std::array<double, tablelength>, 9> m_sudz;
        // full integral in the sudakov form factors
        std::array<std::array<double, tablelength>, 9> m_sudint;
        // lists of min and max values per type
        std::array<double, 9> m_sudmin;
        std::array<double, 9> m_sudmax;

        /* methods */
        // to fill the sudakov tables
        void filltables(double qmin, double qmax, double eps, AlphaStrong& alphas);
        // z times the coupling times the splitting function, summed over all available final state flavours
        double splitting_integrand(double z, double q, double aijnorm, int branchtype, AlphaStrong& alphas);
        // wrapper to sample splitting_integrand along z following a 1/(1-x) distribution, for the numerical integration
        double sample_integrand_z(double y,double q, double aijnorm, int branchtype, AlphaStrong& alphas);
        // to integrate a splitting function along z, at set q, using sample_integrand_z
        double integrate_splitting(double q2max, double q2min, int branchtype, double eps, AlphaStrong& alphas);
        // to get the number of active quark flavour at given scale
        int get_nflav(double mu2);

    public:
        /* methods */
        // constructor
        SudakovTables(double qmin, double qmax, double xmin, double eps, AlphaStrong& alphas, 
                  int order, int quordering, bool smbosons, double charmmass =1.27, 
                  double bottommass =4.19, double topmass =172.6, double Wmass =80.36, double Zmass =91.188, 
                  double Hmass =125., double q0ord =1., double zmaxfixed =0.99);
        // to get the scale corresponding to a certain value of a sudakov form factor
        double get_new_scale(double q2min, int itype);
        // to get the flavour of the new parton from a branching
        int get_new_flavour(int partype, double mu2, int& branchtype);
        // to get the weight for the splitting variable generation
        double get_splitting_weight(double z, int branchtype, double mu2, AlphaStrong& alphas);
};

#endif