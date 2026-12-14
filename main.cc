//#include "zeroes.h"
#include "ogata.hh"
#include <cmath>
#include <iostream>
#include <vector>
#include <function>

static constexpr double h = 1.0e-3;

double psi(double x)
{
    return x* std::tanh(M_PI * 0.5 * std::sinh(x))
}

double psi_prime(double x)
{
    return (M_PI* x * std::cosh(x) + std::sinh(M_PI * std::sinh(x)))/(1+ std::cosh(M_PI * std::sinh(x)))
}


//precomputazione degli zeri
std::vector<double> tabulate_nodes(){
    std::vector<double> nodes(1000,0.);
    for(size_t i=0; i<1000;i++){
        nodes[i] = M_PI * psi(h * J0_zero[i] / M_PI) /h;
    }
    return nodes
}

//precomputazione dei pesi
std::vector<double> tabulate_weights(const std::vector<double> & nodes){
    std::vector<double> weights(1000,0.);
    for(size_t i=0; i<1000;i++){
        double tmp = M_PI * psi_prime(h * J0_zero[i] / M_PI);
        tmp *=  std::cyl_bessel_j(0, nodes[i]);
        tmp+= std::cyl_neumann(0, J0_zero[i])/ std::cyl_bessel_j(1, J0_zero[i+1]);
        weights[i] = tmp;
    }
    return weights
}

double ogata(const std::function<double(double)> &fnc, double y, const std::vector<double> &nodes, const std::vector<double> &weights, double eps = 1.0e-5)
{
    double res=0.;
    for(size_t i=0; i<nodes.size(); i++){
        double tmp = fnc(nodes[i]/y) * weights[i] /y;
        if(i>10 && std::abs(tmp) / std::abs(res) < eps) break;

        res+= tmp;
    }
    return res;
}

int main()
{
    auto nodes = tabulate_nodes();
    auto weights = tabulate_weights(nodes);

    {    //le graffe definiscono uno scope indipendentemente dall'istruzione precedente, utili per classi create temporanemanete, per usare gli stessi simboli senza sovrascrivere
        auto fnc = [](double b){            //lambda function, la keyword auto è più ottimizzata
            return b * exp(-b * b / 2.) / 2.;   //gaussiana * argomento
        };
        std::cout << ogata(fnc,nodes,weights, 1.0e-6)<<std::endl;
    }
}