#include "observables/hausdorff2d.hpp"
#include <iostream>
std::default_random_engine rng(1);
int main(int argc, char **argv) {
    if (argc != 3 || !Universe::initialize(argv[1], "test", 3, 0)) return 1;
    Universe::updateGeometry();
    Simulation::target2Volume = Universe::sliceSizes.at(0);
    Observable::data_dir = argv[2];
    std::cout << "slice sizes";
    for (auto x : Universe::sliceSizes) std::cout << " " << x;
    std::cout << "\n";
    Hausdorff2d average("mean", true);
    average.measure();
    Hausdorff2d sampled("sample", false);
    sampled.measure();
    return 0;
}
