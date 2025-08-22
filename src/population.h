#include <map>
#include <vector>

#include "random.h"

/*!
The \ref Population class is the interface between the \ref Simulation class and the \ref RandomNumbers class. It essentially contains the alleles and their frequencies at one generation that undergo the simulations. One population consists of:
<ul>
    <li>a total number of alles in a population</li>
    <li>a map containing each allele with its number at generation T=0</li>
    <li>a table of the frequencies of each allele at each generation</li>
</ul>
*/

class Population {

protected:

/*! @name Protected attribute
The attribute determines an initial \ref Population, it is: 
<ul>
    <li>_alleles: a map containing each allele with its number at generation T=0</li>
</ul>
*/
///@{
    std::map<std::string,double> _alleles;
///@}

public:

/*! @name Initializing
Each \ref Population is built via one of the two \ref addAllele called by \ref Simulation with the aim of filling out the frequency table \ref tabfrequence and the total number of alleles N in one \ref Population. This can be done by one of two ways:
<ul>
	<li> if the inputs are the fasta file and markers: \ref Population() and \ref addAllele(std::string _bases) </li>
	<li> if the inputs are the population size, the number alleles and their frequencies: \ref Population(size_t taille) and \ref addAllele(std::vector<double> frequences, double) </li>
*/
///@{
Population() {} 
/*!< Constructor for Population when alleles are given through a fasta file */

void addAllele(std::string _bases); 
/*!< reads the FASTA file and adds the found alleles with their repetition to each \ref Population in the map using \ref checkAllele, and then calculates the allele's initial frequency dividing by the number of alleles tallied up in the counter. 
@param _bases: allele represented by its nucleotides
*/
void addAllele(std::vector<double> frequences, double taille); 
/*!< directly adds the alleles' frequency from the input values into the table
@param frequences: the table of frequencies of each allele 
@param taille: the size of the population
*/
void addFitness(std::vector<double> fitnesses); 
/*!< adds the allele's level of fitness to the table tabfitness
@param fitnesses: the allele's level of fitness
*/
///@}

/*! @name Functions for fasta file
These functions are used for the filling out of the map when the inputs are the fasta file and markers
*/
///@{
double compteur=0.0;
/*!< counts the number of the different individuals in a population. After a population is fully initialized, it is the total number of individuals in a population*/
void calcul_F_initial();
/*!< computes the intial frequency of each allele based on their number in a population at generation 0 */
bool checkallele(std::string _bases);
/*!< runs through the _allele map to check if the given allele already exists. If it does, add +1 to the map next to the corresponding allele key.  
@param _bases: the string making up a given allele
@return bool: true if the allele already exists in the map 
*/
void tab_initial();
/*!< fills the tables tabfrequence and tabrandom at generation 0 with the initial allele frequencies */
///@}

/*! @name Getters
These are used by Simulation and RandomNumbers to access some attributes of Population
*/
///@{
std::map<std::string,double> getAlleles() const;
/*!< @return _alleles: the map containing the alleles and their number at generaation 0 */
std::vector<double> getFrequences() const;
/*!< @return tabfrequence: a table containing the frequencies of each allele in a population at a generation */
std::vector<double> getFitnesses() const;
/*!< @return tabfitness: a table containing the level of fitness of each allele at each generation */
///@}

/*! @name Population updates
When a \ref Simulation is performed, it calls the \ref update of each \ref Population and the new frequencies of each \ref Population are directly printed in the output file via the \ref print, so that only the frequencies at generation T are kept.
*/
///@{
void update(bool fasta);
/*!< changes each allele's frequency according to the multinomial function in \ref RandomNumbers
@param fasta: true if a fasta file was given as the input
*/
void print(std::ofstream& outfile);
/*!< prints the current frequencies of the alleles in a population at each generation
@param outfile: file on which the results of each simulation are writen
*/
void printAlleles(std::ofstream&  outfile);
/*!< prints the alleles (string) after the last simulation at generation T
@param outfile: results.txt where the results from the simulations are printed
*/
///@}

/*! @name Public attributes
These attributes are used to calculate the new allele frequencies at each generation and work together with \ref RandomNumbers. They are:
<ul>
    <li>tabfrequence: a table of the frequencies of each allele in a population at a generation</li>
    <li>taballeles: a table of the number of each allele at each generation, only used without the fasta file</li>
    <li>tabfitness: a table of the level of fitness of each allele at each generation</li>
    <li>tabrandom: a copy table of the frequencies of each allele to give to \ref RandomNumbers in order to calculate the new frequencies </li>
    <li>RNB: a random number generator who will give \ref RandomNumbers the frequency table to undergo the simulations</li>
*/
///@{
std::vector<double> tabfrequence;
std::vector <double> taballeles;
std::vector<double> tabfitness;
std::vector<double> tabrandom;

RandomNumbers RNB;
///@}

};
