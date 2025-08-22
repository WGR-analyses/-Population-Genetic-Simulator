#include "random.h"
#include <stdexcept>
#include <string>
#include <iostream>

RandomNumbers::RandomNumbers(long unsigned int g):seed(g) {
	if (seed==0){
		std::random_device rd;
		seed=rd();
	}
	rng.seed(seed);
}
	
int RandomNumbers::uniform_int(int lower, int upper){
	std::uniform_int_distribution<> unif(lower, upper);
	return unif(rng);
}

double RandomNumbers::binomial(const size_t& nbTrials, double proba) {
    double diff=10E-10;
	if((proba-1) < diff and (proba-1)>-diff ) proba=1.0;
    if((proba <0) or (proba>1)) { 
		throw std::invalid_argument("Probability enis out of range [0,1]");
	}
    std::binomial_distribution<> bino(nbTrials, proba);
	
    return bino(rng);
}

//Multinomial have been surcharged, one is with the fitness the other without
void RandomNumbers::multinomial(std::vector<double>& n,const std::vector<double>& s){
	calculationFrequencies(n,s);
	calculationForMultinomial(n);
} 

void RandomNumbers::multinomial(std::vector<double>& n){
	calculationForMultinomial(n);
} 

void RandomNumbers::calculationFrequencies(std::vector<double>& n,const std::vector<double>& s)const{
	if (n.size()!=s.size()){
		throw std::invalid_argument("The number of fitness coeficient does not fit with the number of alleles");
	}
	for(size_t i = 0; i < s.size(); ++i){
		if (s[i]<-1.0){
			 std::string index =std::to_string(i);
			 throw std::invalid_argument("The finess argument of the case "  + index + "in out of the rage -1 to infinity.");		
		 }
	}
    double N =0;
    double somme =0;
	for(auto ni : n) N+=ni;

    for (size_t i =0; i< n.size(); i++){
        somme += n[i] * s[i];
    }
	
	for(size_t i = 0; i < n.size(); ++i){
        n[i]= N* (n[i]*(1+s[i]))/ (N + somme); //Calculation of the new frequencies according to the fitness coefficients
	}
}

void RandomNumbers::calculationForMultinomial(std::vector<double>& n){
	double N = 0;
    for(auto ni : n) N+=ni;
    double Nprime = N; // N'= sum from i=1 to m de N-ki where m is to the position of the case in the vector, in our case Ki=i
    double Nsecond = N;// N''= sum from i=1 to m de N-ni where m is the position of the case in the vector


    for(size_t i = 0; i < n.size(); ++i){
		if(n[i]<0){
			std::string index =std::to_string(i);
			throw std::invalid_argument("The value of the case " + index + " of the vector given in argument is negative");
		}
		
		try{
			double temp = n[i];
			n[i] = binomial(Nprime,(n[i])/Nsecond);
			Nprime-= n[i];
			Nsecond -= temp;  
		}catch(const std::exception& e){
			std::string index =std::to_string(i);
			throw std::invalid_argument("Probability of the case " + index + " of vector given in argument is out of the range [0,1]");		
		}
   }
}

char RandomNumbers::giveATGC(){
	int i=0;
	i=uniform_int(1, 4);
	if(i==1) return 'A';
	if(i==2) return 'T';
	if(i==3) return 'G';
	if(i==4) return 'C';
	else throw std::invalid_argument("Cannot choose and A,T,G,C because i do not belong to the set {1,2,3,4}");
}
