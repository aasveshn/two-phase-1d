#include <iostream>
#include <vector>
#include <algorithm>
#include <memory>
#include "Mesh/Mesh.h"
#include "Solver/Solver.h"




int main()
{
	Mesh mesh(1250);
	auto solver = std::make_unique<Solver>(mesh);
	mesh.SetInitialCondidions();
	solver -> Solve();
		
	return 0;
}
