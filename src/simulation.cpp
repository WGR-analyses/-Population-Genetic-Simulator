#include "simulation.h"
#include <tclap/CmdLine.h>
#include <fstream>


Simulation::Simulation() {}

std::vector<Population*> Simulation::getPopulations() const {
    return P;
}

void Simulation::print(std::ofstream& outfile, size_t line) {

    if(outfile.is_open()) {
        outfile<< '\t' << std::endl;
        outfile << line;
        compteurSim = compteurSim + 1;

        for(auto pop : P) {
            outfile << '\t';
            pop->print(outfile);
        }
        if (compteurSim == T) {
            outfile << std::endl;
            for(auto pop : P) {
                pop->printAlleles(outfile);
                outfile << '\t';
            }
        }
        outfile << std::endl;
    }
}

void Simulation::run() {

    std::ofstream results;
    results.open("results.txt");

    for(size_t j(0); j < T; j++) {
          for(auto pop : P) {
             if (j==0) {
                 if(fichier_fasta){
                     pop->calcul_F_initial();
                 }
             } else {
               pop->update(fichier_fasta);
             }
          }
          print(results, j);
    }
    results.close();
}

Simulation::Simulation(double t,  int r, std::vector<double> fit, std::vector<int> m, std::string cfile) {

  T=t;
  R=r;
  markers = m;
  
  for(int i=0; i<R; ++i) {
      P.push_back(new Population);
  } 
  load_configuration(cfile);  
  for (auto pop : P){
	  pop->addFitness(fit);
	  }
  fichier_fasta = true;
}

Simulation::Simulation(int argc, char **argv) {

    try {
        TCLAP::CmdLine cmd("Population Genetic Simulator");

        //necessary fields
        TCLAP::ValueArg<int> dure("T", "duration", "The length (in number of generations) of the simulation", false, 10, "int"); 
        cmd.add(dure);
        TCLAP::ValueArg<int> simu("R", "simulation", "Number of simulations", false, 3, "size_t"); 
        cmd.add(simu);

        //if given the alleles and their initial frequency
        TCLAP::ValueArg<double> taill("N", "Size", "Size of the population", false, 10, "int"); 
        cmd.add(taill);
        TCLAP::ValueArg<int> allele("A", "alleles", " Number of alleles in the population", false, 3, "int"); 
        cmd.add(allele);
        TCLAP::MultiArg<double> frequence("f", "frequencies", "The initial frequencies of the alleles", false, "double"); 
        cmd.add(frequence);
        TCLAP::MultiArg<double> fitness("s", "fitness", "The fitnesses coefficients of the alleles", false, "double");
        cmd.add(fitness);

        //if given a list of markers and a fasta file to analyse
        TCLAP::MultiArg< int> mark("m" , "markers", "The markers of the alleles to analyze", false, "int");
        cmd.add(mark);
        TCLAP::ValueArg<std::string> cfil("c", "config", _CFILE_TEXT_, false, "", "string");
        cmd.add(cfil);

        cmd.parse(argc, argv);

        double taille(taill.getValue());
        std::string cfile = cfil.getValue();

        T=dure.getValue();
        R=simu.getValue();
        int alleles(allele.getValue());
        std::vector<double> frequences(frequence.getValue());
        fitnesses=fitness.getValue();
        markers= mark.getValue();
        double somme(0);
        compteurSim = 0;

        if ( not dure.isSet() and not taill.isSet() and  not simu.isSet() and not allele.isSet() and cfile.empty() and markers.empty() and frequences.empty()) {

            frequences.push_back(0.5);
            frequences.push_back(0.2);
            frequences.push_back(0.3);
            fichier_fasta = false;
            
            for(int i=0; i<R; ++i) {
                P.push_back(new Population);
            }
            
            for (size_t i(0); i<P.size(); ++i) {	//if the alleles and their frequencies are given
                P[i]->addAllele(frequences, taille);
                P[i]->addFitness(fitnesses);
            } 
            throw std::runtime_error ("simulation rapide:");
        }
        
        if(not simu.isSet() or not dure.isSet()) {	//verification du R,T, même s'il oublie de mettre on simule avec les valeurs par defaut qu'il faudrait lui prevenir dans le readme
            throw std::runtime_error ("you always need to give -T and -R and they have to be positive");
        }
        if(taille<=0 or T<=0 or R<=0 or alleles<=0) {	//tests if the time and population size aren't negative values
           throw std::runtime_error ("the time, the amount of alleles, the size or the number of simulation can't be negative or equal to 0");
        }
        
        if(markers.empty() and frequences.empty()) {
				throw std::runtime_error ("Do you want to pass through fasta file or with your own frequencies? for the Fasta file: -T -R -m, -c and for your own frequencies: -T -R -N -A -f. For more information, do: ./PopulationSimulator -h");
		}

        for(int i=0; i<R; ++i) {
            P.push_back(new Population);
        }

        if (not cfile.empty() and not markers.empty()) {
            if(not frequences.empty() or taill.isSet() or allele.isSet()) {
                 throw std::runtime_error ("Do you want to pass through fasta file or with your own frequencies? for the Fasta file: -T -R -m, -c and for your own frequencies: -f -N -T -R. For more information, do: ./PopulationSimulator -h");
            } else {
                for (auto element: markers) {
                    if (element < 0) {
                         throw std::runtime_error ("a marker can't be negative");
                    }
                }
                load_configuration(cfile);	
				for(auto pop : P) {
					pop->addFitness(fitnesses);
				}
                fichier_fasta = true;
            }
        } else {    
			if((not cfile.empty() and  markers.empty()) or ( cfile.empty() and not markers.empty())) {
				throw std::runtime_error ("Do you want to pass through fasta file or with your own frequencies? for the Fasta file: -T -R -m, -c and for your own frequencies: -T -R -N -A -f. For more information, do: ./PopulationSimulator -h");
			}
			
			if(not taill.isSet()) throw std::runtime_error ("Need a number of individual");
			if(not allele.isSet()) throw std::runtime_error ("Need a number of alleles");	
			
			if(not frequences.empty() and taill.isSet() and allele.isSet()) {
				int taillefrequence (frequences.size());
			   
				if (taillefrequence != alleles) {
					throw std::runtime_error ("The amount of frequencies must be equal to the number of alleles");
				}
				
				for (auto element: frequences) {
					if(element < 0) {
						throw std::runtime_error ("Frequencies can't be negative");
					}				
					somme +=element;
					if (element > 1 or element <0) {
						throw std::runtime_error ("The frequencies must be between 0 and 1");
					}
				}
				double diff=10E-10;
				if(not((somme-1.0) < diff and (somme-1.0)>-diff)){
					throw std::runtime_error ("The sum of the frequencies must be 1.");
				}
				
				if (fitnesses.size() > frequences.size()){
					throw std::runtime_error ("there cannot be more fitness coefficients than alleles");
				}

				for(auto coeff : fitnesses){
					if(coeff < -1){
						throw std::runtime_error ("A fitness coefficient cannot be inferior to -1");
					}
				}
				
				fichier_fasta = false;
				
				for (size_t i(0); i<P.size(); ++i) {	//if the alleles and their frequencies are given
					P[i]->addAllele(frequences, taille); 
					P[i]->addFitness(fitnesses);
				}
			}
        }     
    }    
    catch ( std::runtime_error &e) {
		throw std::runtime_error(e.what());
    }
}

void Simulation:: load_configuration(const std::string &infile) {
    try {

       std::ifstream fichier_fasta(infile);
       std::string key, item, line;
       std::vector <char> sequence;

       if (fichier_fasta.is_open()) {
           while (std::getline(fichier_fasta, line)) {
               if(line[0] == '>') {
                  finding_markers(sequence);
                  sequence.clear();
                  continue;
               }
               for(size_t i=0; (i<line.size()); i++) {
                   if (line.size() > 10E5) {
                       throw std::runtime_error ("your fasta file is too big");
                   }
                   sequence.push_back(line[i]);
               }
           }
           finding_markers(sequence);
           sequence.clear();
           fichier_fasta.close();
        } else throw (std::runtime_error("Could not open configuration file " + infile));
    }
    catch (std::runtime_error &e) {
		throw(std::runtime_error("Error with configuration file " + infile + ": " + e.what()));
	}
}

void Simulation:: finding_markers(const std::vector <char> &seq) {

    int i = seq.size();
    if(seq.empty()) {
        return;
    }
    for(auto element: markers) {
        if (element >= i) {
            throw std::runtime_error ("at least one of your markers is too big");
        }
    }
    std::string allele;
    for(auto indice : markers) {
        if(seq[indice] == 'a' or seq[indice] == 'c' or seq[indice] == 't' or seq[indice] == 'g' or seq[indice]=='N'){
            if (seq[indice]=='N') {
                char i =RNG.giveATGC();
                allele += i;
            }
            if(seq[indice] == 'a'){
                char i = 'A';
                allele += i;
            }
            if(seq[indice] == 'c'){
                char i = 'C';
                allele += i;
            }
            if(seq[indice] == 't'){
                char i = 'T';
                allele += i;
            }
            if(seq[indice] == 'g'){
                char i = 'G';
                allele += i;
            }
        }
        else (allele += seq[indice]);
    }
     for(int i(0); i<R; ++i) {        //adds the allele to each population iterating in the table of populations
        P[i] -> addAllele(allele);
    }
}


