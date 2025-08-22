#include <iostream>
#include <fstream>
#include <cstddef>
#include "population.h"
#include "random.h"

std::map<std::string,double> Population::getAlleles() const {
  return _alleles;
}

std::vector<double> Population::getFrequences() const {
  return tabfrequence;
}

std::vector<double> Population::getFitnesses() const{
  return tabfitness;
}

void Population::addFitness(std::vector<double> fitnesses) {
	
  if (tabfrequence.empty()) {
	  for (size_t i(0); i<_alleles.size(); ++i) {
			tabfitness.push_back(0);
	  }
  } else {
	   for (size_t i(0); i<tabfrequence.size(); ++i) {
		   tabfitness.push_back(0);
		}
  }
  if (not fitnesses.empty()) {	
	  for (size_t i(0); i<fitnesses.size(); ++i) {
		  tabfitness[i] = fitnesses[i];
	  }
  }    
}

void Population::addAllele(std::string _base) {

    compteur += 1;

    if(not checkallele(_base) or _alleles.empty()) {
		_alleles.insert(std::pair<std::string,double> (_base, 1));
    }
}

void Population::addAllele(std::vector<double> fq, double taille) {
   
    double allele (0);
    double compteur_alleles(0);

    for(size_t i(0); i<(fq.size()-1); ++i) {
        tabfrequence.push_back(fq[i]);
        allele = fq[i] * taille;
        taballeles.push_back(allele);
        compteur_alleles += allele;
	}
	
    tabfrequence.push_back(fq[fq.size()-1]);
    taballeles.push_back(taille-compteur_alleles);
    compteur = taille;
}

void Population::update(bool fasta) {

    if(fasta) {
        RNB.multinomial(tabrandom,tabfitness);
        
        double sum =0;		
		size_t index=0;
		double max  = tabrandom[0];
		for(size_t i=0; i<tabrandom.size(); ++i){
			sum+=tabrandom[i];
			
			if(max<tabrandom[i]){
				max=tabrandom[i];
				index=i;				
			}
		}
		if(sum!=compteur){
			tabrandom[index]+=(compteur-sum);			
		}
        
        for(size_t i(0); i<tabrandom.size(); ++i) {
            tabfrequence[i] = tabrandom[i]/compteur;
        }
    } else {
        RNB.multinomial(taballeles,tabfitness);
        
        double sum =0;		
		size_t index=0;
		double max  = taballeles[0];
		for(size_t i=0; i<taballeles.size(); ++i){
			sum+=taballeles[i];
			
			if(max<taballeles[i]){
				max=taballeles[i];
				index=i;				
			}
		}
		if(sum!=compteur){
			taballeles[index]+=(compteur-sum);			
		}
		       
        for(size_t i(0); i<taballeles.size(); ++i) {
            tabfrequence[i] = taballeles[i]/compteur;
        }
    }
}

bool Population::checkallele(std::string _bases) {

    for (auto& element: _alleles) {			//browses the map to search for given allele
        if (element.first == _bases) {
            element.second += 1;			//if present, add +1 to the map next to the corresponding allele key
            return true;
        }
    }
    return false;
}

void Population::tab_initial() {
    for(auto element:_alleles) {
        tabfrequence.push_back(element.second); 	//table to calculate the initial frequences
        tabrandom.push_back(element.second);  		//table with the frequencies for RandomNumbers
    }
}

void Population::print(std::ofstream&  outfile) {
    for(auto frequence : tabfrequence) {
        outfile << frequence;
        outfile << "|";
    }
}
void Population::calcul_F_initial() {
    tab_initial();
    for(auto& element : tabfrequence) {
      element = element/compteur;
    }
}

void Population::printAlleles(std::ofstream&  outfile) {
    for (auto element: _alleles) {
        outfile <<element.first;
        outfile << "|";
    }
    outfile << std::endl;
}

