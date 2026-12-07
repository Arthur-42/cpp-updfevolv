#include "UpdfGrid.h"
#include "Branchings.h"
#include <cmath>
#include "TH3.h"
#include "TFile.h"

#define UG_VERBOSE 1 
using std::log;

// calculate the bin edges for the x axis of the grid
static inline void x_gridder(double (&bins)[51], double bmin, double bmax)
{
    // define the special coarse spacing
    double xcoarse[6];
    xcoarse = {log(bmin), log(0.01), log(0.1), log(0.4), log(0.9), log(bmax)};
    // calculate the size of steps in the subdivisions
    double stepfine[5];
    for (int i=0; i<5; i++) {
        stepfine[i] = (xcoarse[i+1] - xcoarse[i])/10.;
    }
    // calculate the bin edges
    bins[0] = xcoarse[0];
    int incr = 0;
    for (int j=0; j<5; j++) {
        for (int k=0; k<10; k++) {
            bins[incr+1] = bins[incr] + stepfine[j];
            incr += 1;
        }
    }
}

// calculate the bin edges fot the kt or q axis of the grid
static inline void gridder(double (&bins)[51], double bmin, double bmax)
{
    double step;
    double logbmin;
    logbmin = log(bmin);
    step = (log(bmax) - logbmin)/50.;
    for (int i=0; i<51; i++) {
        bins[i] = logbmin + step * i;
    }
}

// constructor
UpdfGrid::Updfgrid(double xmin, double xmax, double ktmin, double ktmax, double qmin, double qmax)
/* 
    parameters to be passed to make_grids  
*/
{
    make_grids(xmin, xmax, ktmin, ktmax, qmin*qmin, qmax*qmax);
}

// to build the grids
void UpdfGrid::make_grids(double xmin, double xmax, double ktmin, double ktmax, double q2min, double q2max)
/* 
    (x/kt/q)min : lower bound for the (x/kt/scale) axis of the grid 
    (x/kt/q)max : upper bound for the (x/kt/scale) axis of the grid
*/
{
    double xbins[51] = {0.};
    double ktbins[51] = {0.};
    double q2bins[51] = {0.};
    double q2binmids[51] = {0.};

    // calculate the bin edges
    x_gridder(xbins, xmin, xmax);
    gridder(ktbins, ktmin, ktmax);
    gridder(q2bins, q2min, q2max);
    /* note that the q axis works a bit differently : the bin [q2_i, q2_i+1] 
      (= [log(q_i^2), log(q_i+1^2)]) holds the density of partons up to the scale q_i */

    // calculate the bin centers for the q2 axis
    for (int i=0; i<50; i++) {
      q2binmids[i] = (q2bins[i] + q2bins[i+1])/2.;
    }
    q2binmids[50] = q2bins[50] + 0.1; // add 1 value in the overflow

    m_q2bins = q2bins;
    m_q2binmids = q2binmids;

    // construct the 3d-grids
    *gluongrid = new("gluon_grid","gluons;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *downgrid = new("down_grid","downs;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *adowngrid = new("adown_grid","anti-downs;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *upgrid = new("up_grid","ups;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *aupgrid = new("aup_grid","anti-ups;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *strangegrid = new("strange_grid","stranges;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *astrangegrid = new("astrange_grid","anti-stranges;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *charmgrid = new("charm_grid","charms;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *acharmgrid = new("acharm_grid","anti-charms;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *bottomgrid = new("bottom_grid","bottoms;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *abottomgrid = new("abottom_grid","anti-bottoms;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *topgrid = new("top_grid","anti-tops;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *atopgrid = new("atop_grid","anti-tops;x;kt;q",50,xbins,50,ktbins,50,qbins);
    /**photongrid = new("photon_grid","photons;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *Zgrid = new("Z_grid","Zs;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *Wminusgrid = new("Wminus_grid","Wminuss;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *Wplusgrid = new("Wplus_grid","Wpluss;x;kt;q",50,xbins,50,ktbins,50,qbins);
    *Higgsgrid = new("Higgs_grid","Higgss;x;kt;q",50,xbins,50,ktbins,50,qbins);*/
}

// to fill the grids
void UpdfGrid::add_parton(parton part, double q2old, double q2next)
/*

*/
{
    double ktx, kty, lx, lkt2, weightl, lq2;
    double lq2old, lq2next;
    int flavour, ind;

    // get the parton data
    ktx = part.ktx;
    kty = part.kty;
    lx = log(part.x);
    lkt2 = log(ktx*ktx + kty*kty);
    weightl = part.weight / part.x; // log scale weight
    flavour = part.flavour;

    lq2old = log(q2old);
    lq2next = log(q2next);

    // fill the grid of the corresponding flavour, at each eligible scale : 
    // the parton is put in each scale bin [q2_i, q2_i+1] provided it 
    // existed up to scale q_i
    ind = 0;
    while ((m_q2bins[i] < lq2next) && (ind <=50))
    {
      if (lq2old <= m_q2bins[i]) {
        lq2 = m_q2binmids[i];  // middle of the bin [q2_i, q2_i+1]
        switch (flavour)
        {
        case 0:
          gluongrid->Fill(lx, lkt2, lq2, weightl); break;
        case 1:
          downgrid->Fill(lx, lkt2, lq2, weightl); break;
        case -1:
          adowngrid->Fill(lx, lkt2, lq2, weightl); break;
        case 2:
          upgrid->Fill(lx, lkt2, lq2, weightl); break;
        case -2:
          aupgrid->Fill(lx, lkt2, lq2, weightl); break;
        case 3:
          strangegrid->Fill(lx, lkt2, lq2, weightl); break;
        case -3:
          astrangegrid->Fill(lx, lkt2, lq2, weightl); break;
        case 4:
          charmgrid->Fill(lx, lkt2, lq2, weightl); break;
        case -4:
          acharmgrid->Fill(lx, lkt2, lq2, weightl); break;
        case 5:
          bottomgrid->Fill(lx, lkt2, lq2, weightl); break;
        case -5:
          abottomgrid->Fill(lx, lkt2, lq2, weightl); break;
        case 6:
          topgrid->Fill(lx, lkt2, lq2, weightl); break;
        case -6:
          atopgrid->Fill(lx, lkt2, lq2, weightl); break;
        }
      }
      ind += 1;
    }    
}

