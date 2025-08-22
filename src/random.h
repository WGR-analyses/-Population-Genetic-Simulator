#ifndef RANDOM_H
#define RANDOM_H

#include <random>
#include <vector>
#include <algorithm>


/*!
  This is a random number class based on standard c++-11 generators.
*/

class RandomNumbers {
    
public:
/*! @name Initializing */
///@{
    RandomNumbers(unsigned long int s=0);
/*!< The constructor initializing the generator \ref rng with an optionally provided seed or by default it is seeded with a *random_device*.
@param seed: unsigned long int >0 used to initialize a pseudorandom number generator
*/
///@}

/*! @name Probability Distributions

*/
///@{
    int uniform_int(int lower=0, int upper=100);
/*!< Produces random integer values, uniformly distributed on the given closed interval 
@param lower: the lower bound of the interval, 0 by default
@param upper: the upper bound of the interval, 100 by default
@return a discrete uniform distribution
*/


/*! @name Multinomial and binomial distributions
These functions are used by the Population class to compute the new frequencies of each allele at every generation for the various simulations. 
  
Multinomial uses the biomial distribution, taking a vector of positive or null real numbers and giving back a vector with the different frequencies.
*/
    double binomial(const size_t& nbTrials, double probability);
/*!< Computes a random number according to the binomial discrete distribution
@param nbTrials: the number of trials 
@param probability: the probability between 0 and 1
@exception probability must be between 0 and [0,1]
@return a real random number following the binomial distribution
*/
    void multinomial(std::vector<double>& n);
    void multinomial(std::vector<double>& n, const std::vector<double>& s);
/*!< Multinomial takes a vector of positive or null real number and modifies Population's taballele vector with the new calculated frequencies. The surchage of multinomial can accept a vector of fitness. The frequencies are adjusted according to the fitness of each allele befor the calculation.
@param n: vector with the number of trials in each case. Here it is the number of replica for each allele
@exception each allele frequencies (vector n) must be positive.
@exception each fitness value(vector n) must be bigger that -1.
@param s: s is the vector with the fitness for each allele.
*/
    char giveATGC();
/*!< Function used to randomly select a nucleotide to replace an unknown one in the fasta file. The random choosing is done following the uniform distribution.
@return a single nucleotide A, T, G or C*/
///@}

private:
    std::mt19937 rng;
/*!< The generator \ref rng is a Mersenne twister *mt19937* engine. */ 
    long int seed;
/*!< The optional seed to compute random numbers */
    void calculationFrequencies(std::vector<double>& n,const std::vector<double>& s)const;
/*!< CalculationFrequencies adjusts the frequencies according to the fitness coefficients
@param n: vector with the different alleles in a population 
@param s: vector with the allele's fitness coefficients
*/
   void calculationForMultinomial(std::vector<double>& n);
/*!< CalculationForMultinomial makes the whole calculation for multinomial. It changes each frequencies for each generation.
@param n: vector with the different alleles in a population 
*/
};

extern RandomNumbers *_RNG;

#endif //RANDOM_H
