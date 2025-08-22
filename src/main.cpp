#include "simulation.h"

int main(int argc, char **argv) {   
    try {
		Simulation s(argc, argv);
		s.run();	
	}
	catch(std::runtime_error &e) {
		std::cerr << e.what() << std::endl;
	}	   
    catch(std::invalid_argument &e) {
		std::cerr << e.what() << std::endl;
	}	  
    return 0;
}

