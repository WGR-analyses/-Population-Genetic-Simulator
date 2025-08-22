#include <vector>
#include "population.h"
#include <iostream>

/*!
  The Simulation class is the main class in this program. It constructs the different populations, identical at generation 0, according to user-specified parameters and \ref run "runs" the simulation across all populations. The printing of Simulation results after each new generation is done by looping on the populations each printing their allele's frequencies.

  A Simulation is made of a vector with R populations, which are pointers to \ref Population objects. These populations are constructed with the function \ref add_allele in \ref Population. There can also be a table of markers.

  Generations advance from 0 until the total number of generations \ref T.
*/

class Simulation {

public:

/*! @name Initialization
  Simulation takes the command-line options and extracts the following parameters from them:

  * @param N: size of a Population
  * @param T: number of generations the Simulation will run for
  * @param R: number of simulations that will run at one time and thus the number of populations created
  * @param A: number of alleles in a Population
  * @param f: frequencies of the given alleles
  * @param m: indices marking certain positions in a sequence defining an allele
*/
///@{
   Simulation(int, char**);
/*!< The main constructor for a simulation
@exception T and R have to be given and have to be positive
@exception cfile must be a fasta file
@exception negativity: the time, the amount of alleles, the size or the number of simulation can't be negatif or equal to 0
@exception incoherence: either use the fasta file with the inputs: -T -R -m, -c or your own frequencies: -T -R -f -N -A
@exception markers have to be positive whole numbers
@exception frequency amount must be equal to the number of Alleles
@exception frequencies have to be positive and between 0 and 1, their sum must be 1
*/
   Simulation(double t, int r, std::vector<double> fit, std::vector<int> m, std::string cfile);
/*!< The constructor for running a test on the \ref run function in Simulation
@param t: number of generations
@param r: number of simulations that will be done ie. the number of populations
@param m: the markers making up an allele
@param cfile: the fasta file with the genomic sequences
*/ 
   Simulation();
///@}

/*! @name Configuration
  Configurating a \ref Simulation means to initialise its table P of pointers to the \ref Population objetcs. Initially, at generation 0, all the populations in the \ref P table are the same with the given values.

  If the configuration of the \ref Population is performed with an input fasta file. Each genomic sequence in the fasta file is read via \ref load_configuration who calls \ref finding_markers to extract the wanted allele. Each line in the file results in a call to \ref add_allele for each of the populations. The file is read until there are no more sequences in it.

  If the configuration of a \ref Population is directly configured from the input terminal providing N and A, the \ref addAllele function from Population is called for each frequency given, without using the \ref loadConfiguration and \ref finding_markers functions. 
*/
///@{
   void load_configuration(const std::string &infile); 
/*!< Reads the genomic sequences of the fasta file one by one, giving them to finding_markers. 
@param infile: the fasta file extracted from TCLAP
@exception infile: your fasta file is too big
@exception infile: could not open configuration file
@exception infile: error with configuration file
*/
   void finding_markers(const std::vector<char> &seq); 
/*!< Extracts the bases corresponding to the markers from the given sequence in order to make a string corresponding to an allele. Gives this string to each of the Populations in P. 
@param seq: a line from the fasta file corresponding to the genomic sequence of an individual
@exception markers: at least one of the markers is too big
*/
///@}

/*! @name Running the simulation
  Each simulation is performed by calling \ref run once which calls \ref Population's update for each of the populations contained in \ref Simulation until generation T is reached. The results are directly printed in the output document "results". 
*/
///@{
   void run(); 
/*!< Runs the simulation by iterating on the P table, calling each \ref Population's own update function*/
   void print(std::ofstream& outfile, size_t line); 
/*!< The results are printed directly after each new generation is calculted via the \ref print function which calls each population's respective \ref print function. 
@param outfile: the results outfile 
@param line of the corresponding generation*/
   RandomNumbers RNG; 
/*!<The random number generator*/
///@}

/// @name Getter
///@{
   std::vector<Population*> getPopulations() const;
/*!< \returns The populations in the table P */
///@}


private:

/*! @name Private attributes
A Simulation is made of:
<ul>
    <li>R: a number of populations, each running their own simulation</li>
    <li>T: a number of generations for which the simulations will run</li>
    <li>P: a table of pointers to its different populations</li>
    <li>fichier_fasta: a bool returning true if the input is done via a fasta file</li>
    <li>markers: a table of markers determining the composition of the alleles from the fasta file, if the fichier_fasta is true</li>
    <li>fitnesses: a table of the fitness level of each allele, by default 0</li>
    <li>compteurSim: counts the generation number so that when compteurSim=T the alleles are printed on results.txt</li>
*/
///@{
    int R;
    double T;
    std::vector < Population* > P;
    bool fichier_fasta;
    std::vector <int> markers;
    std::vector<double> fitnesses; 
    int compteurSim;
///@}

};

#define _CFILE_TEXT_ "Configuration file name"
