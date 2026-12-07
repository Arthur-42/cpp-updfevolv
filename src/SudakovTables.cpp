#include "SudakovTables.h"
#include "lo_splittings.h"
#include "nlo_splittings.h"
#include "nnlo_splittings.h"
#include "AlphaStrong.h"
#include "utilities1.h"
#include "utilities2.h"
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>

using std::sqrt, std::log, std::abs, std::max, std::pow, std::exp;
namespace lo = lo_splittings;
namespace nlo = nlo_splittings;
namespace nnlo = nnlo_splittings;
namespace util1 = utilities1;
namespace util2 = utilities2;

static const double pi = 3.14159265358979;
static const double aqed = 0.0072973525693; // QED coupling (at mZ)
static const double sin2w = 0.23;  // sin^2(theta_W)
static const double cos2w = 0.77;  // cos^2(theta_W)
static const double e2u = 4./9.;   // up quark QED charge squared
static const double e2d = 1./9.;   // down quark QED charge squared
static const double t3u = 0.5;     // up quark weak isospin
static const double t3d = -0.5;    // down quark weak isospin
static const double uqm = 2.16E-3; // up quark mass [GeV]
static const double dqm = 4.7E-3;  // down quark mass [GeV]
static const double sqm = 92.9E-3; // strange quark mass [GeV]

/*
branchtypes : 
0  : g   -> g g
1  : q   -> g q
2  : q_i -> q_i g
3  : g   -> q q
4  : q_i -> qbar_i g
5  : q_i -> q_j g  (i neq j)
6  : q_i -> qbar_j g  (i neq j)

itypes : 
0-6 : same as branchtypes
7   : g -> anything (= 0+3)
8   : q -> anything (= 1+2+4+5+6) 
*/

// constructor
SudakovTables::SudakovTables(double qmin, double qmax, double xmin, double eps, AlphaStrong& alphas, 
                             int order, int quordering, bool smbosons, double charmmass =1.27, 
                             double bottommass =4.19, double topmass =172.6, double Wmass =80.36, double Zmass =91.188, 
                             double Hmass =125., double q0ord =1., double zmaxfixed =0.99)
/*
    qmin       : lower scale of the tables
    qmax       : upper scale of the tables
    eps        : precision of the integrations
    alphas     : instance of AlphaStrong (the running coupling)
    order      : the order of the computations 1: LO; 2: NLO; 3: NNLO
    quordering : the ordering scheme 0: angular ordering; 1: virtual ordering; 2: no z dependance in a_s(q) 
    smbosons   : do we add the non-QCD bosons contributions to the branchings
    [...]mass  : mass of the [...] quark/boson
    q0ord      : reference scale used for angular or virtual ordering
    zmaxfixed  : fixed zmax used if quordering = 2
*/
{
    m_order = order;
    m_qordering = quordering;
    m_xmin = xmin;
    m_smbosons = smbosons;
    m_charmmass = charmmass;
    m_bottommass = bottommass;
    m_topmass = topmass;
    m_Wmass = Wmass;
    m_Zmass = Zmass;
    m_Hmass = Hmass;
    m_q0ord = q0ord;
    m_zmaxfixed = zmaxfixed;

    filltables(qmin*qmin, qmax*qmax, eps, alphas);
}

// to fill the sudakov tables
void SudakovTables::filltables(double q2min, double q2max, double eps, AlphaStrong& alphas)
/*
    q2min   : lower scale (squared) of the table
    q2max   : upper scale (squared) of the table
    eps    : precision of the integrations
    alphas : instance of AlphaStrong (the running coupling) to be passed to the splitting function
*/
{
    double sc2min, sc2max;
    double x3lmin, x3lmax, x3ldif;
    double qinlist; 
    double temp_sudz = 0.;
    double temp_sudint = 0.;
    int nf_light, n_boson;

    x3lmin = log(q2min);
    x3lmax = log(q2max);
    x3ldif = (x3lmax - x3lmin) / (static_cast<double>(tablelength));

    m_scales2[0] = q2min;
    for(int node = 1; node < tablelength; node++)
    {
        qinlist = exp(x3lmin + x3ldif * node);
        // force first eligible node to heavy quark or boson mass
        nf_light = 3;
        if((qinlist >= m_charmmass) && (nf_light != 4)){
            nf_light = 4;
            qinlist = m_charmmass;
        }
        if((qinlist >= m_bottommass) && (nf_light != 5)){
            nf_light = 5;
            qnow = m_bottommass;
        }
        if((qinlist >= m_topmass) && (nf_light != 6)){
            nf_light = 6;
            qnow = m_topmass;
        }
        // this part will be useful when non-QCD splittings will be added
        n_boson = 1;
        if((qinlist >= m_Wmass) && (n_boson != 3)){
            n_boson = 3;
            qnow = m_Wmass;
        }
        if((qinlist >= m_Zmass) && (n_boson != 4)){
            n_boson = 4;
            qnow = m_Zmass;
        }
        if((qinlist >= m_Hmass) && (n_boson != 5)){
            n_boson = 5;
            qnow = m_Hmass;
        }

        m_scales2[node] = qinlist*qinlist;
    }

    for(int itype = 0; itype < 9; itype++)
    {
        sc2min = q2min;

        m_sudint[itype][0] = 0.;
        m_sudmin[itype] = 0.;
        m_sudmax[itype] = -9999999.; // default fake value

        if(itype <= 6){
            sc2max = sc2min;
            m_sudz[itype][0] = integrate_splitting(sc2max, sc2min, itype, eps, alphas);
        }

        for(int inode=1; inode < tablelength; inode++)
        {
            sc2max = m_scales2[inode];

            if(itype <= 6){
                temp_sudz = integrate_splitting(sc2max, sc2min, itype, eps, alphas);
                m_sudz[itype][inode] = temp_sudz;
                // approximate q integral (a_s fixed after z integration)
                temp_sudint = m_sudint[itype][inode-1] + temp_sudz * log(sc2max/sc2min);
                m_sudint[itype][inode] = temp_sudint;

                sc2min = sc2max;

                if(temp_sudint > m_sudmax[itype]) m_sudmax[itype] = temp_sudint;
            }
            // gluon initial states
            else if(itype == 7){
                m_sudz[itype][inode] = m_sudz[0][inode] + m_sudz[3][inode]; // is it useful ?
                temp_sudint = m_sudint[0][inode] + m_sudint[3][inode];
                m_sudint[itype][inode] = temp_sudint;
                if(temp_sudint < m_sudmin[itype]) m_sudmin[itype] = temp_sudint;
                if(temp_sudint > m_sudmax[itype]) m_sudmax[itype] = temp_sudint;
            }
            // quark initial states
            else if(itype == 8){
                m_sudz[itype][inode] = m_sudz[1][inode] + m_sudz[2][inode] + m_sudz[4][inode] + m_sudz[5][inode] + m_sudz[6][inode];
                temp_sudint = m_sudint[1][inode] + m_sudint[2][inode] + m_sudint[4][inode] + m_sudint[5][inode] + m_sudint[6][inode];
                m_sudint[itype][inode] = temp_sudint;
                if(temp_sudint < m_sudmin[itype]) m_sudmin[itype] = temp_sudint;
                if(temp_sudint > m_sudmax[itype]) m_sudmax[itype] = temp_sudint;
            }
        }   
    }
}

// z times a_s times the splitting function for a given branchtype
// note that it is already summed on the available final state flavours !
double SudakovTables::splitting_integrand(double z, double q, double aijnorm, int branchtype, AlphaStrong& alphas)
/*
    z          : the splitting variable
    q          : the scale
    aijnorm    : the normalisation for the near quark mass threshold term (expected 10/log(q2max/q2min))
    branchtype : the type of splitting, see below
    alphas     : instance of AlphaStrong passed by reference
*/
{
    const double tolerance = 0.005; // tolerance for neartresh 
    double integrand = 0.;  
    double psplit = 0.;
    bool neartresh = false; // are we close to a mass threshold ?
    bool iabs = true;
    int nflav = 3;
    double aijnorm = 1.;
    double as1;

    if(q >= m_charmmass){
        nflav = 4;
        if(util1::lmb_eq(q, m_charmmass, -tolerance)) neartresh = true; // relative tolerance, slightly different from the original
    }
    if(q >= m_bottommass){
        nflav = 5;
        if(util1::lmb_eq(q, m_bottommass, -tolerance)) neartresh = true;
    }
    if(q >= m_topmass){
        nflav = 6;
        if(util1::lmb_eq(q, m_topmass, -tolerance)) neartresh = true;
    }

    // computation of a_s / 2pi
    switch (m_qordering)
    {
        // angular ordering, dynamical 
        case 0:   
            as1 = alphas.running(q*q*(1.-z)*(1.-z)) / (2*pi);
            break;
        
        // virtuality ordering, dynamical !!! error in the original
        case 1:   
            as1 = alphas.running(q*q*(1.-z)) / (2*pi);
            break;

        // angular ordering, fixed in alpha_s
        case 2:   
            as1 = alphas.running(q*q) / (2*pi);
            break;
    }

    // computation of the splitting function
    switch (branchtype)
    {
        // g -> gg
        case 0:
            // LO
            psplit = lo::dqcP0GGS(z) * lo::dqcP0GGR(z) + lo::dqcP0GGA(z);
            // NLO
            if(m_order > 1){
                psplit += as1 * nlo::GG1SFUNC(z, nflav);
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * (nnlo::P2GGA(z, nflav) + nnlo::P2GGB(z, nflav)) / 8.;
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * (nnlo::A2GG(z) + nnlo::SOFTG(z)) / 4.;
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;

        // q -> gq
        case 1:
            // LO
            psplit = lo::dqcP0GFA(z);
            // NLO
            if(m_order > 1){
                psplit += as1 * nlo::FG1SFUNC(z, nflav);
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * nnlo::P2GQA(z, nflav) / 8.;
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * nnlo::A2GQ(z) / 4.;
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;
    
        // q_i -> q_i g
        case 2:
            // LO
            psplit = lo::dqcP0FFR(z) * lo::dqcP0FFS(z);
            // NLO
            if(m_order > 1){
                psplit += as1 * ((nlo::PP1SFUNC(z, nflav) + nlo::PM1SFUNC(z, nflav))/2. + 
                                 (nlo::FF1SFUNC(z, nflav) - nlo::PP1SFUNC(z, nflav))/(2.*nflav));
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * (nnlo::P2NSB(z, nflav) + (nnlo::P2NSPA(z, nflav) + nnlo::P2NSMA(z, nflav))/2. 
                                       + (nnlo::P2PSA(z, nflav) + nnlo::P2NSSA(z,nflav))/(2.*nflav)) / 8.;
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * (nnlo::A2QQNS(z) + nnlo::SOFTQ2(z)) / 4.;
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;

        // g -> qq
        case 3:
            // LO
            psplit = 2 * nflav * lo::dqcP0FGA(z);
            // NLO
            if(m_order > 1){
                psplit += as1 * nlo::GF1SFUNC(z, nflav);
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * nnlo::P2GQA(z, nflav) / 8.;
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * nnlo::A2QG(z) / 4.;
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;

        // q_i -> qbar_i g
        case 4:
            // LO
            psplit = 0.;
            // NLO
            if(m_order > 1){
                psplit += as1 * ((nlo::PP1SFUNC(z, 1) - nlo::PM1SFUNC(z, 1))/2. // nflav = 1 for those ?
                                 + (nlo::FF1SFUNC(z, nflav) - nlo::PP1SFUNC(z, nflav))/(2.*nflav));  
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * ((nnlo::P2NSPA(z, nflav) - nnlo::P2NSMA(z, nflav))/2. 
                                       + (nnlo::P2PSA(z, nflav) - nnlo::P2NSSA(z, nflav))/(2.*nflav)) / 8.;
                // no near mass treshold ?   
            }
            break;

        // q_i -> q_j g
        case 5:
            // LO
            psplit = 0.;
            // NLO
            if(m_order > 1){
                psplit += as1 * (nflav-1) * (nlo::FF1SFUNC(z, nflav) - nlo::PP1SFUNC(z, nflav)) / (2.*nflav);
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * (nflav-1) * (nnlo::P2PSA(z, nflav) + nnlo::P2NSSA(z, nflav)) / (2.*8.*nflav);
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * nnlo::A2QQ(z) / (4.*2.); // divide by 2 to separate q and qbar
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;

        // q_i -> qbar_j g
        case 6:
            // LO
            psplit = 0.;
            // NLO
            if(m_order > 1){
                psplit += as1 * (nflav-1) * (nlo::FF1SFUNC(z, nflav) - nlo::PP1SFUNC(z, nflav)) / (2.*nflav);
            }
            // NNLO
            if(m_order > 2){
                psplit += as1 * as1 * (nflav-1) * (nnlo::P2PSA(z, nflav) - nnlo::P2NSSA(z, nflav)) / (2.*8.*nflav);
                // near mass threshold
                if(neartresh){
                    psplit += aijnorm * as1 * as1 * nnlo::A2QQ(z) / (4.*2.);
                    if(iabs) psplit = abs(psplit);
                }
            }
            break;
    }

    // Ievol = 1 in the original
    psplit = psplit * z;

    // putting the correct prefactors 
    integrand = as1 * psplit;

    return integrand;
}

// wrapper to sample splitting_indegrand following a 1/(1-z) distribution, for the numerical integration
double SudakovTables::sample_integrand_z(double y,double q, double aijnorm, int branchtype, AlphaStrong& alphas)
/*
    y          : the sampling variable to generate z
### parameters for splitting integrand ###
    q          : the scale
    aijnorm    : the normalisation for the near quark mass threshold term (expected 10/log(q2max/q2min))
    branchtype : the type of splitting, see below
    alphas     : instance of AlphaStrong passed by reference
*/
{
    const double epsilon = 1.E-15;
    double z1min = 0.1;
    double z1max, z1, z, z1weight;
    // TBA : the possibility to specify a zmin

    z1max = 1. - epsilon;
    if(m_qordering == 0) z1min = max(epsilon, (m_q0ord/sqrt(q2max)));
    else if(m_qordering == 1) z1min = max(epsilon, (m_q0ord*m_q0ord / q2max));
    else if(m_qordering == 2) z1min = 1. - m_zmaxfixed;

    z1 = z1min * pow((z1max / z1min), y);
    z1weight = z1 * log(z1max / z1min);

    z = 1. - z1;

    return z1weight * splitting_integrand(z, q, aijnorm, branchtype, alphas);
}

// to integrate a splitting function along z, at set q, using sample_integrand_z
double SudakovTables::integrate_splitting(double q2max, double q2min, int branchtype, double eps, AlphaStrong& alphas)
/*
    q2max      : upper bound of scale squared (in the grid), also the scale at which to evaluate
    q2min      : lower bound of scale squared (in the grid), needed to calculate aijnorm
    branchtype : the type of branching
    eps        : the desired precision for the integration
    alphas     : reference to an instance of AlphaStrong (the running coupling)
*/
{
    double q;

    q = sqrt(q2max);
    aijnorm = 0;
    if(q2max != q2min) aijnorm = 10./log(q2max/q2min); 

    // lambda expression to keep only the y dependance, for the integration
    auto splitting_lmbd = [q, aijnorm, branchtype, alphas](double y){
        return sample_integrand_z(y, q, aijnorm, branchtype, alphas);
    };

    return util2::dgadap(0., 1., &splitting_lmbd, eps);
}

// to get the scale corresponding to a certain value of a sudakov form factor
double SudakovTables::get_new_scale(double q2min, int itype)
/*

*/
{
    double R, sudlow, D, stest, q2test, coupling;
    int itype;
    double rvec[1];
    ranlxd(rvec, 1);

    R = rvec[0];
    if(R == 0) R = 0.0001; // to be amended

    sudlow = util2::divdifd(m_sudint[itype], m_scales2, tablelength, q2min); // needs to be checked
    D = -log(R);
    stest = D + sudlow;
    if(stest > m_sudmax[itype]) stest = m_sudmax[itype];

    q2test = util2::divdifd(m_scales2, m_sudint[itype], tablelength, stest);

    return q2test;
}

// to get the number of active quark flavour at given scale
int SudakovTables::get_nflav(double mu2)
/*

*/
{
    double q; 
    int nflav = 3;
    q = sqrt(mu2);

    if(q >= m_charmmass){
        nflav = 4;
    }
    if(q >= m_bottommass){
        nflav = 5;
    }
    if(q >= m_topmass){
        nflav = 6;
    }
    return nflav;
}

// to get the flavour of the new parton from a branching
int SudakovTables::get_new_flavour(int partype, double mu2, int& branchtype)
/*

*/
{
    int itype, new_flavour, nflav;
    double total_from_q, total_from_g;
    double thr_g_to_gg;
    double thr_q_to_gq, thr_qi_to_qig, thr_qi_to_qbarig, thr_qi_to_qjg;
    double branch_trigger, flavour_trigger;
    double thr_d, thr_ad, thr_u, thr_au, thr_s, thr_as, thr_c, thr_ac, thr_b, thr_ab, thr_t, denom;
    double thr_1, thr_2, thr_3, thr_4;
    double rvec[2];
    ranlxd(rvec, 2);

    switch (partype)
    {
    // gluon initial state
    case 0:  
        itype = 7;
        // integral along z of all the splittings from a gluon
        total_from_g = util2::divdifd(m_sudz[itype], m_scales2, tablelength, mu2);
        // (cumulative) ratios of the different kind of splittings
        // here only one threshold is needed
        thr_g_to_gg = util2::divdifd(m_sudz[0], m_scales2, tablelength, mu2) / total_from_g;
        // choice of the branching type
        branch_trigger = rvec[0];
        if(branch_trigger < thr_g_to_gg){ // g -> gg  
            branchtype = 0; 
            // the next parton is a gluon
            new_flavour = 0;
        }
        else{ // g -> qq
            branchtype = 3;
            // the next parton is a quark, but wich one ?
            nflav = get_nflav(mu2);
            denom = 2.*nflav;
            // (cumulative) ratios for the different kinds of quarks
            thr_d = 1./denom;
            thr_ad = thr_d + 1./denom;
            thr_u = thr_ad + 1./denom;
            thr_au = thr_u + 1./denom;
            thr_s = thr_au + 1./denom;
            if(nflav >= 4){
                thr_as = thr_s + 1./denom;
                thr_c = thr_as + 1./denom;
            }
            else{
                thr_as = 1.;
                thr_c = 0.;
            }
            if(nflav >= 5){
                thr_ac = thr_c + 1./denom;
                thr_b = thr_ac + 1./denom;
            }
            else{
                thr_ac = 1.;
                thr_b = 0.;
            }
            if(nflav >= 6){
                thr_ab = thr_b + 1./denom;
                thr_t = thr_ab + 1./denom;
            }
            else{
                thr_ab = 1.;
                thr_t = 0.;
            }
            // choice of the quark/antiquark
            // notice that inactive flavours are never considered as [0, 1] is covered before
            flavour_trigger = rvec[1];
            if(flavour_trigger < thr_d) new_flavour = 1;
            else if(flavour_trigger < thr_ad) new_flavour = -1;
            else if(flavour_trigger < thr_u) new_flavour = 2;
            else if(flavour_trigger < thr_au) new_flavour = -2;
            else if(flavour_trigger < thr_s) new_flavour = 3;
            else if(flavour_trigger < thr_as) new_flavour = -3;
            else if(flavour_trigger < thr_c) new_flavour = 4;
            else if(flavour_trigger < thr_ac) new_flavour = -4;
            else if(flavour_trigger < thr_b) new_flavour = 5;
            else if(flavour_trigger < thr_ab) new_flavour = -5;
            else if(flavour_trigger < thr_t) new_flavour = 6;
            else new_flavour = -6;
        }
        break;

    // quark initial state
    default: 
        itype = 8;
        // integral along z of all the splittings from a quark
        total_from_q = util2::divdifd(m_sudz[itype], m_scales2, tablelength, mu2);
        // (cumulative) ratios of the different kind of splittings
        thr_q_to_gq = util2::divdifd(m_sudz[1], m_scales2, tablelength, mu2) / total_from_q;
        thr_qi_to_qig = thr_q_to_gq + util2::divdifd(m_sudz[2], m_scales2, tablelength, mu2) / total_from_q;
        thr_qi_to_qbarig = thr_qi_to_qig + util2::divdifd(m_sudz[4], m_scales2, tablelength, mu2) / total_from_q;
        thr_qi_to_qjg = thr_qi_to_qbarig + util2::divdifd(m_sudz[5], m_scales2, tablelength, mu2) / total_from_q;
        // choice of the branching type
        branch_trigger = rvec[0];
        if(branch_trigger < thr_q_to_gq){ // q -> g q
            branchtype = 1;
            // the next parton is a gluon
            new_flavour = 0;
        }
        else if(branch_trigger < thr_qi_to_qig){ // q_i -> q_i g
            branchtype = 2;
            // the next parton keeps the same flavour
            new_flavour = partype;
        }
        else if(branch_trigger < thr_qi_to_qbarig){ // q_i -> qbar_i g
            branchtype = 4;
            // the next parton's flavour flips sign
            new_flavour = -partype;
        }
        else if(branch_trigger < thr_qi_to_qjg){ // q_i -> q_j g (j neq i)
            branchtype = 5;
            // the next parton is a different quark of the same sign, but which one ?
            std::vector<int> available_flavours({1,2,3});
            int flavour_sign = 1;
            if (partype < 0) flavour_sign = -1;
            // lists the available flavours (in absolute value)
            nflav = get_nflav(mu2);
            if(nflav >= 4) available_flavours.push_back(4);
            else available_flavours.push_back(20); // should never be accessed, but put here by precaution
            if(nflav >= 5) available_flavours.push_back(5);
            else available_flavours.push_back(20);
            if(nflav == 6) available_flavours.push_back(6);
            else available_flavours.push_back(20);
            // the flavour of the current parton must not be available
            available_flavours.erase(abs(partype) - 1);
            // (cumulative) ratios for the different kinds of quark
            thr_1 = 1./static_cast<double>(nflav - 1);
            if(nflav >= 4) thr_2 = thr_1 + 1./(static_cast<double>(nflav - 1));
            else thr_2 = 1.;
            if(nflav >= 5) thr_3 = thr_2 + 1./(static_cast<double>(nflav - 1));
            else thr_3 = 1.;
            if(nflav == 6) thr_4 = thr_3 + 1./(static_cast<double>(nflav - 1));
            else thr_4 = 1.;
            // choice of the quark
            flavour_trigger = rvec[1];
            if(flavour_trigger < thr_1) new_flavour = available_flavours[0];
            else if(flavour_trigger < thr_2) new_flavour = available_flavours[1];
            else if(flavour_trigger < thr_3) new_flavour = available_flavours[2];
            else if(flavour_trigger < thr_4) new_flavour = available_flavours[3];
            else new_flavour = available_flavours[4];
            // correct sign
            new_flavour = flavour_sign*new_flavour;
        }
        else{ // q_i -> qbar_j g (j neq i)
            branchtype = 6;
            // the next parton is a different quark of the opposite sign, but which one ?
            std::vector<int> available_flavours({1,2,3});
            int flavour_sign = -1;
            if (partype < 0) flavour_sign = 1;
            // lists the available flavours (in absolute value)
            nflav = get_nflav(mu2);
            if(nflav >= 4) available_flavours.push_back(4);
            else available_flavours.push_back(20); // should never be accessed, but put here by precaution
            if(nflav >= 5) available_flavours.push_back(5);
            else available_flavours.push_back(20);
            if(nflav == 6) available_flavours.push_back(6);
            else available_flavours.push_back(20);
            // the flavour of the current parton must not be available
            available_flavours.erase(abs(partype) - 1);
            // (cumulative) ratios for the different kinds of quark
            thr_1 = 1./static_cast<double>(nflav - 1);
            if(nflav >= 4) thr_2 = thr_1 + 1./(static_cast<double>(nflav - 1));
            else thr_2 = 1.;
            if(nflav >= 5) thr_3 = thr_2 + 1./(static_cast<double>(nflav - 1));
            else thr_3 = 1.;
            if(nflav == 6) thr_4 = thr_3 + 1./(static_cast<double>(nflav - 1));
            else thr_4 = 1.;
            // choice of the quark
            flavour_trigger = rvec[1];
            if(flavour_trigger < thr_1) new_flavour = available_flavours[0];
            else if(flavour_trigger < thr_2) new_flavour = available_flavours[1];
            else if(flavour_trigger < thr_3) new_flavour = available_flavours[2];
            else if(flavour_trigger < thr_4) new_flavour = available_flavours[3];
            else new_flavour = available_flavours[4];
            // correct sign
            new_flavour = flavour_sign*new_flavour;
        }
        break;
    }

    return new_flavour;
}

// to get the weight for the splitting variable generation
double SudakovTables::get_splitting_weight(double z, int branchtype, double mu2, AlphaStrong& alphas)
/*

*/
{
    double wnum, wdenom;
    wnum = splitting_integrand(z, sqrt(mu2), 10., branchtype, alphas);
    wdenom = util2::divdifd(m_sudz[branchtype], m_scales2, tablelength, mu2);

    return wnum/wdenom;
    /* Note that in the case of a final state with multiple quark flavours possible,
       splitting_integrand comes with an unwelcome flavour factor (from the summation on 
       those available quark flavours). But this factor is also present in wdenom, 
       so the two cancel and we indeed get the correct expression here */
}