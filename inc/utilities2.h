#ifndef UTILITIES2_H
#define UTILITIES2_H
#include <array>
#include <cmath>
#include <algorithm>

// check what it was in the original
#define INTER 2

using std::abs, std::min, std::sqrt;

static inline double DSUM(double F1F, double F2F, double F3F, double AA, double BB)
{
    return (5./18.) * (BB-AA) * (F1F + 1.6*F2F + F3F); 
}

namespace utilities2
{
    // to perform an adaptative Gaussian integration 
    // author T. JOHANSSON, LUND UNIV. COMPUTER CENTER, 1973
    // reference THE AUSTRALIAN COMPUTER JOURNAL,3 P.126 AUG. -71
    template <typename F>
    double dgadap(double A0, double B0, const F* func, double eps)
    /*
        a0  : lower bound of integration
        b0  : upper bound of integration
        func   : pointer to the function of 1 variable to integrate
        eps : the desired relative accuracy (absolute if the integral is too small)
    */
    {
        int IFU, L, I;
        double RED, SUM, C, W1, U2, SOLD, SS;
        std::array<int, 300> N;
        std::array<double, 300> A, B, F1, F2, F3, S;
    
        if(eps < 1.E-8) eps = 1.E-8;

        RED = 1.3;
        L = 0;
        I = 0;
        SUM = 0.;
        C = sqrt(15.)/5.;
        A[0] = A0;
        B[0] = B0;
        F1[0] = (*func)(0.5 * (1.+C) * A0 + 0.5 * (1.-C) * B0);
        F2[0] = (*func)(0.5 * (A0+B0));
        F3[0] = (*func)(0.5 * (1.-C) * A0 + 0.5 * (1.+C) * B0);
        IFU = 3;
        S[0] = DSUM(F1[0], F2[0], F3[0], A0, B0);

        loop : 
            do
            {
                L += 1;
                N[L] = 3;
                eps = eps * RED;
                A[I+1]  = A[I] + C*(B[I] - A[I]);
                B[I+1]  = B[I];
                A[I+2]  = A[I] + B[I] - A[I+1];
                B[I+2]  = A[I+1];
                A[I+3]  = A[I];
                B[I+3]  = A[I+2];
                W1      = A[I] + (B[I] - A[I])/5.;
                U2      = 2. * W1 - (A[I] + A[I+2])/2.;
                F1[I+1] = (*func)(A[I] + B[I] - W1);
                F2[I+1] = F3[I];
                F3[I+1] = (*func)(B[I] - A[I+2] + W1);
                F1[I+2] = (*func)(U2);
                F2[I+2] = F2[I];
                F3[I+2] = (*func)(B[I+2] + A[I+2] - U2);
                F1[I+3] = (*func)(A[I] + A[I+2] - W1);
                F2[I+3] = F1[I];
                F3[I+3] = (*func)(W1);

                IFU = IFU + 6;
                if(IFU > 5000) return SUM; 

                S[I+1] = DSUM(F1[I+1], F2[I+1], F3[I+1], A[I+1], B[I+1]);
                S[I+2] = DSUM(F1[I+2], F2[I+2], F3[I+2], A[I+2], B[I+2]);
                S[I+3] = DSUM(F1[I+3], F2[I+3], F3[I+3], A[I+3], B[I+3]);
                SS     = S[I+1] + S[I+2] + S[I+3];

                I = I + 3;
                if(I > 300) return SUM; // default error return, should implement error handling

                SOLD = S[I-3];
            } 
            while (abs(SOLD - SS) > (eps * (1. + abs(SS)) / 2.));
    
            SUM += SS;
            I = I - 4;
            N[L] = 0;
            L = L - 1;

            while (L != 1)
            {
                N[L] = N[L] - 1;
                eps = eps / RED;
                if(N[L] != 0) goto loop;
                I = I - 1;
                L = L - 1;
            }

            return SUM;
    }

    // to perform a tabular interpolation using symmetrically placed argument points
    // original from Kernlib Revision 1.1.1.1  1996/02/15 17:48:36  mclareni
    template <typename T, std::size_t nN>
    double divdifd(const std::array<T, nN>& F, const std::array<T, nN>& A, int NN, double X)
    /*

    */
    {
        int N, M, MPLUS, IX, IY, MID, NPTS, IP, L, ISUB, I, ind, indd, J;
        double SUM;
        bool EXTRA;
        std::array<double,20> TT, DD;

        // START.  FIND SUBSCRIPT IX OF X IN ARRAY A.
        N = NN-1; // C++ arrays of length NN start at 0 and end at NN-1 !
        M = min(INTER, min(N-1, 10));
        MPLUS = M+1;
        IX = 0;
        IY = NN+1;

        if(A[0] > A[N]){
            // SEARCH DECREASING ARGUMENTS
            do // we want IX < X < IY
            {
                MID = (IX+IY)/2;
                if(X <= A[MID]) IX = MID;
                else IY = MID;
            } 
            while (IY-IX > 1);
        }
        else{
            // SEARCH INCREASING ARGUMENTS
            do
            {
                MID = (IX+IY)/2;
                if(X >= A[MID]) IX = MID;
                else IY = MID;
            } 
            while (IY-IX > 1);
        }

        // COPY REORDERED INTERPOLATION POINTS INTO (TT(I),DD(I)), SETTING
        // *EXTRA* TO TRUE IF M+2 POINTS TO BE USED.
        NPTS = M + 2 - (M % 2);
        IP = 0;
        L = 0;

        do
        {
            ISUB = IX+L;
            if((0 <= ISUB) && (ISUB <= N)){ // check of the validity of the index
                TT[IP] = A[ISUB];
                DD[IP] = F[ISUB];
                IP = IP+1;
            }
            else NPTS = MPLUS;
            L = -L;
            if(L >= 0) L = L+1;
        } 
        while (IP < NPTS);

        EXTRA = (NPTS != MPLUS);

        // REPLACE DD BY THE LEADING DIAGONAL OF A DIVIDED-DIFFERENCE TABLE, 
        // SUPPLEMENTED BY AN EXTRA LINE IF *EXTRA* IS TRUE.
        for(ind = 0; ind < M; ind++){
            if(EXTRA){
                ISUB = M - ind;
                DD[M+1] = (DD[M+1] - DD[M-1]) / (TT[M+1] - TT[ISUB-1]);
            }
            I = M;
            for(J = ind; J < M; J++){
                ISUB = I - ind;
                DD[I] = (DD[I] - DD[I-1]) / (TT[I] - TT[ISUB-1]);
                I = I-1;
            }
        }

        // EVALUATE THE NEWTON INTERPOLATION FORMULA AT X, AVERAGING TWO VALUES
        // OF LAST DIFFERENCE IF *EXTRA* IS TRUE.
        SUM = DD[M];
        if(EXTRA) SUM = 0.5*(SUM + DD[M+1]);
        for(indd = M-1; indd >= 0; indd--){
            SUM = DD[indd] + (X - TT[indd])*SUM;
        }

        return SUM;
    }
}

#endif