#include <gtest/gtest.h>
#include "random.h"
#include "simulation.h"
#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>


RandomNumbers *_RNG = new RandomNumbers(23948710923);
double makeSum(const std::vector<double>& v){
    double sum=0.0;
    for (size_t i=0; i < v.size(); ++i){
         sum=sum+v[i];
     }
 return sum;
}

TEST(Random, multinomial1) {
    size_t sizeTab=2;
    size_t NBsimulation = 100;
    double NBSforMean = 100.0; //should be equal to NBsimulation in double
    double absError= 2.44;
    
    std::vector<double> v = {2.0, 6.0};//Number of element have to be equal to sizeTab
    std::vector<double> vOut (sizeTab,0);
        
	//New population genration using multinomial
	std::vector <std:: vector<double>> vs (NBsimulation);
    for (size_t i=0; i < NBsimulation; ++i){
		vs[i]=v;
		_RNG-> multinomial(vs[i]);
     }
     
    //Mean after calculation
    for(size_t i=0; i<NBsimulation;++i){
        for(size_t j=0; j<sizeTab;++j){
          vOut[j]+=(vs[i][j])/(NBSforMean);
        }
    }
	
	//Comparison of vector before and after multinomial
    for(size_t i=0; i<sizeTab;++i){
        EXPECT_NEAR(v[i],vOut[i], absError);
    }
}

TEST(Random, multinomial2) {
   size_t NBsimulation = 100;
   double NBsimulationR = 100.0;//should be equal to NBsimulation
   double sizeTabR =2.0;
   double absError =0.01;

   std::vector<double> v = {4.0, 1.0}; //Number of element have to be equal to sizeTabR
   std::vector<double> vSimulation =v;
   double meanBefore=makeSum(v)/sizeTabR;
   
	//New population generation using multinomial and global mean calculation
   double NbAllele=0;
   for (size_t i=0; i < NBsimulation; ++i){
	   vSimulation=v;
		_RNG->multinomial(vSimulation);
		for (size_t j=0; j < vSimulation.size(); ++j){
			NbAllele+=vSimulation[j];
		}
    }
	double meanAfter = NbAllele/(sizeTabR*NBsimulationR);

   //Comparision mean before and mean after multinomial
   EXPECT_NEAR(meanBefore, meanAfter, absError);
}

TEST(Random, multinomial3) {
	size_t sizeTab=3;
	size_t NBsimulation = 100;
	double NBSforMean = 100.0; //should be equal to NBsimulation in double
	
	std::vector<double> vOut (sizeTab,0);
	double absError=0.1;
	std::vector<double> v = {2.0, 6.0, 3.0};
	std::vector<double> vAdapted = v;
	std::vector<double> s = {3.0,0.0, -0.5};

	//Adaptation of v according to the coef of fitness
    double N=0;
    double sumNS=0;
	for(auto vi : v) N+=vi;
	for (size_t i=0; i< v.size(); i++){
        sumNS += v[i] * s[i];
    }
	for (size_t i=0; i < vAdapted.size(); ++i){
		 vAdapted[i]= v[i]*(1+s[i])/(N+sumNS);
	 }
	double nAdapted=0;
	for(auto vAdaptedi : vAdapted) nAdapted+=vAdaptedi;
	double frac= N/nAdapted;
	for (size_t i=0; i < vAdapted.size(); ++i){
		 vAdapted[i]= vAdapted[i]*frac;
	}
	
	//New population generation using multinomial
	std::vector <std:: vector<double>> vs (NBsimulation);
	for (size_t i=0; i < NBsimulation; ++i){
		 vs[i]=v;
		_RNG-> multinomial(vs[i], s);
	}
	
	//Means of iterations
	for(size_t i=0; i<NBsimulation;++i){
		for(size_t j=0; j<sizeTab;++j){
			vOut[j]+=(vs[i][j])/(NBSforMean);
		}
	}

	//Comparison of vector before and after multinomial
	for(size_t i=0; i<sizeTab;++i){
		EXPECT_NEAR(vAdapted[i],vOut[i], absError);
	}
}

TEST(Random, multinomial4) {
	size_t NBsimulation = 100;
	double NBsimulationR = 100.0;//should be equal to NBsimulation
	double sizeTabR=3.0;
	double absError=0.01;

	std::vector<double> v = {3.0, 6.0, 2.0};//Number of element have to be equal to sizeTabR
	std::vector<double> s = {0.5, -0.2, 1.0};
	std::vector<double> vSimulation =v;

	std::vector<double> vAdapted = v; //Adaptation according to the fitness values

	//Adaptation of v according to the coef of fitness, and mean calculation of this vector
    double N=0;
    double sumNS=0;
	for(auto vi : v) N+=vi;
	for (size_t i=0; i< v.size(); i++){
        sumNS += v[i] * s[i];
    }
	for (size_t i=0; i < vAdapted.size(); ++i){
		 vAdapted[i]= v[i]*(1+s[i])/(N+sumNS);
	 }
	double nAdapted=0;
	for(auto vAdaptedi : vAdapted) nAdapted+=vAdaptedi;
	double frac= N/nAdapted;
	for (size_t i=0; i < vAdapted.size(); ++i){
		 vAdapted[i]= vAdapted[i]*frac;
	}
	double meanBefore=makeSum(vAdapted)/sizeTabR;

	//New population generation using multinomial and global mean calculation
   double NbAllele=0;
	for (size_t i=0; i < NBsimulation; ++i){
		vSimulation=v;
		_RNG->multinomial(vSimulation, s);
		for (size_t j=0; j < vSimulation.size(); ++j){
			NbAllele+=vSimulation[j];
		}
	}
	double meanAfter = NbAllele/(sizeTabR*NBsimulationR);
	
   //Comparision mean before and mean after multinomial
	EXPECT_NEAR(meanBefore, meanAfter, absError);
}

TEST(Random, multinomial5) {
  std::vector<double> v = {-1.0};
  bool success = true;
  try{
	  _RNG->multinomial(v);
	}catch(const std::exception& e){
		success=false;
	}
	EXPECT_FALSE(success);
}

TEST(Random, multinomial6) {
  std::vector<double> v = {1.0};
  std::vector<double> s = {-2.0};
  bool success = true;
  try{
	  _RNG->multinomial(v,s);
	}catch(const std::exception& e){
		success=false;
	}
	EXPECT_FALSE(success);
}

TEST(Random, giveATGC){
	bool result =false;
	char Nucleotide = _RNG->giveATGC();
	if(('A' == Nucleotide) or ('T' == Nucleotide) or ('G' == Nucleotide) or ('C' == Nucleotide)){
		result=true;
	}
	EXPECT_TRUE(result);
}


TEST(Simulation, load_configuration) {

  Simulation simu;
  simu.load_configuration("../data/test.fa");
  for( auto population : simu.getPopulations() ){
    EXPECT_FALSE(population->getAlleles().empty());
	}

}


TEST(Simulation, run) {

    std::vector<int> markers{2,3,4,5};
	std::vector<double> fitnesses{1};
    Simulation simu(100, 3, fitnesses, markers,"../data/test.fa");
    simu.run();
    std::ifstream results ("../data/results.txt");
    std::ifstream control ("../data/output_testfa_N2_T100_m248.txt");
    std::string lineR,lineC;

    for (size_t j(0); j< simu.getPopulations().size(); j++){
        std::vector<double> finalF(simu.getPopulations()[j]->getFrequences());
        for(auto freq : finalF){
            EXPECT_TRUE((freq >= 0) && (freq <= 1));
			}
		}
}

TEST(Population, addAllele){

	Population pop1;
	Population pop2;

	//1st method, only one parameter
    pop1.addAllele("ATG");
    EXPECT_TRUE( pop1.getAlleles().begin()->first == "ATG");

	//2nd method
	std::vector<double> fq {0.2,0.3,0.4};
	pop2.addAllele(fq, 3);
	EXPECT_EQ(pop2.getFrequences()[0], 0.2);
}

TEST (Population, addFitness){

	//Case where the user doesn't provide any fitness coefficient

	Population pop1;
	pop1.addAllele("ATG");
	pop1.calcul_F_initial();
	std::vector<double> tab1;
	pop1.addFitness(tab1);
	EXPECT_EQ(pop1.getFitnesses()[0], 0);

	//Case where we have the appropriate number of coefficients

	Population pop2;
	pop2.addAllele("ATG");
	pop2.calcul_F_initial();
	std::vector<double> tab2(1,10);
	pop2.addFitness(tab2);
	EXPECT_EQ(pop2.getFitnesses()[0], 10);

}

TEST(Population, calcul_F_initial){


	Population pop;
	for(size_t j(0); j<3 ; j++){
		pop.addAllele("ATG");
	}
	pop.addAllele("GAT");
	pop.calcul_F_initial();
	double f1(0.75);
	double f2(0.25);
	EXPECT_DOUBLE_EQ( pop.getFrequences()[0] , f1);
	EXPECT_DOUBLE_EQ( pop.getFrequences()[1] , f2);

}


int main(int argc, char **argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
