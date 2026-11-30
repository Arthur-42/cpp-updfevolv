#include <iostream>
#include <array>
#include "AlphaStrong.h"
#include "utilities2.h"

//using namespace std;
namespace util2 = utilities2;

double poly(double x, double a, double b)
{
  return a*x*x + b;
}

int main(int argc,char **argv)
{
/* for those type g++ -o testmain.cpp AlphaStrong.cpp -lm */

  // AlphaStrong first test
  /*
  AlphaStrong alphas1(1);
  AlphaStrong alphas2(2);
  AlphaStrong alphas3(3);

  std::cout << "LO a_s(1) : " << alphas1.running(1.) << std::endl;
  std::cout << "NLO a_s(1) : " << alphas2.running(1.) << std::endl;
  std::cout << "NNLO a_s(1) : " << alphas3.running(1.) << std::endl;
  */

  // dgadap first test
  /*
  double value;
  double aa, bb;
  aa = 1.;
  bb = 0.;

  auto functi = [aa, bb](double x){return poly(x, aa, bb);};

  value = util2::dgadap(0., 1., &functi, 0.0001);

  std::cout << "int x^2 from 0 to 1 = "<< value << std::endl;
  */

  std::array<double, 10> xvalues;
  std::array<double, 10> yvalues;
  double aa, bb, x0, incr, result;
  aa = 1.;
  bb = 0.;
  x0 = 0.;
  incr = 0.3;

  for(int i = 0; i < 10; i++){
    xvalues[i] = x0 + incr*i;
    yvalues[i] = poly(xvalues[i], aa, bb);
  }

  result = util2::divdifd(yvalues, xvalues, 10, 2.);

  std::cout << "2^2 = " << result << std::endl;


  return(0);
}