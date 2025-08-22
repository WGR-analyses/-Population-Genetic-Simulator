# Population Genetic Simulator

The program simulates the evolution of a population of individuals over time following the Wright-Fisher model.

## Motivation

It was made to observe how populations, over a long period of time, tend to come to an equilibrium with a dominating allele. 

## Installation

The following softwares need to be installed prior to running the program: `TCLAP`, `CMAKE`, `GTEST`

Clone the program from GIT with SSH or HTTPS using the following command: `git clone SSH/HTTPS-link`
<br>Make a `build` folder at the same level as the `src` and `doc` folders: `mkdir build` 

In order to build the Rplot graph after having run the simulations, you need to download PlotSimulation.R in the `build` folder.

## Compiling the program

To compile the program, first go into the 'build folder: `cd build`
<br>Then execute: `cmake ..` `make`

Now executables should have been generated and you are ready to run the program. 

## Running the program

Running the program requires two necessary entry fields: `-T` and `-R`

To run the program using a fasta file, write also: `./PopulationSimulator` followed by `-c` and `-m` 
<br>To run the program using known allele frequencies, write also: `./PopulationSimulator` followed by `-N`, `-A` and `-f`
<br>For both usages, you can specify alleles fitnesses coefficients : `s` just after `-R` (first case) or after frequencies (second case).
<p>
These parameters represent the following:

Parameter | What it represents | Type
----------|-------------------|---------
T | number of generations | int
R | number of simulations | size_t
c | config file name | string
m | allele markers | int
N | population size | int
A | number of alleles | int
f |allele's frequencies | double
s |allele's fitness coefficients | double

After having done the simulations, it is also possible to view the results in a graph using the command: `Rscript PlotSimulation.R results.txt`

## The executables generated

The generated executables will be `PopulationSimulator` and `testPopulationSimulator`. 
<br>These will be used when running the program..

## Examples

### Example of a command with a fasta file

This is a possible command: `./PopulationSimulator -T 10 -R 2 -s 0.5 -m 1 -m 2 -m 73 -m 114 -c mitogenes.fa`
<p>
Its parameters are:
<br>* T: 10 generations
<br>* R: 2 simulations
<br>* s: fitness coefficient of 0.5 for the first allele
<br>* m: markers at the positions 1, 2, 73, 114
<br>* c: fasta file mitogenes.fa

Now execute the command: `Rscript PlotSimulation.R results.txt` to view the results in the file Rplots.pdf.

### Example of a command with the alleles and their frequencies

This is a possible command: `./PopulationSimulator -T 4 -R 2 -N 5 -A 3 -f 0.3 -f 0.5 -f 0.2 -s 0.2 -s 0.7`
<p>
Its parameters are:
<br>* T: 4 generations
<br>* R: 2 simulations
<br>* N: 5 individuals in a population
<br>* A: 3 different types of alleles
<br>* f: 0.3, 0.5 and 0.2 are the frequencies of the 3 alleles
<br>* s: fitness coefficient of 0.2 for the first allele and 0.7 for the second one.

Now execute the command: `Rscript PlotSimulation.R results.txt` to view the results in the file Rplots.pdf.

## The results 

The outfile is `results.txt` in the `build` folder.
<br> These will include the frequencies of each allele at each generation for each simulation. The output file will look like this:

![Result example](data/screenshot_resultat.png)

This is a possible generated Rplot graph:

![Graph example](data/screenshot_graphique.png)

## Generating the documentation

To generate the documentation, in the folder `build`, execute: `make doc`
<p>
This will have made a `doc` folder at the same level as build. 
<br>To see the documentation, click on the folders `doc` and `html` where you will find the link titled `annotated.html` with the doxygen description of the classes Simulation, Population and RandomNumbers. 

## Testing the program - comment tester le programme? avec quels paramètres ?

There are 11 tests you can run on the program in order to make sure that it is still working properly :
<p>
You can use `make test` to get a simplified view of all tests results.
<p>
For a detailled description of every unit test,  use `./testPopulationSimulator`.

### Test example

![Test example](data/screenshot_test.jpeg)








