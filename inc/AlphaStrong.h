#ifndef ALPHASTRONG_H
#define ALPHASTRONG_H

class AlphaStrong
{
    private:
        /* data */
        // order of computations
        int m_order;
        // tolerance for comparison
        double m_tol = 1.E-9;
        // quark masses squared
        double m_quarkmasses2[3];
        // a_s(mu20) related
        double m_mu20;      // reference scale
        double m_as0;       // reference value
        // changing during operation
        int m_regions = 0;
        double m_starts[4] = {0., 0., 0., 0.};
        double m_stops[4] = {0., 0., 0., 0.};
        int m_flavs[4] = {0, 0, 0, 0};
        int m_direct = 0;
        // did an error occur ?
        bool m_errorflag = false;

        /* methods */
        // to indicate which flavour thresholds are in the way
        void get_limits(double mu2ini, double mu2fin);
        // to integrate the beta function via Runge Kutta 4 method
        double integrate_beta(double mu2ini, double mu2fin, double asini, int nflav);
        // to get the number of flavours active at the current scale
        int get_nflav(double mu2, bool& ihit);
        // to recalculate a_s at a flavour treshold
        double do_jump(double asold, int nfjump);
        // beta function in powers of a = as/(4*pi)
        double fbeta(double a, int nflav);
        // 
        static double as_jumpup(double asold);

    public:
        /* methods */
        // constructor
        AlphaStrong(int order, double mu20 =8315.25, double as0 =0.118, double cmass =1.27, double bmass =4.19, double tmass =172.6);
        // to get a_s / 2pi at the desired scale
        double running(double mu2);
};

#endif