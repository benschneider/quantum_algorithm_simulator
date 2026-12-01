#include "stim.h"
#include <chrono>
#include <cstdio>
#include <iostream>
#include <random>
int main(int argc, char** argv) {
    if (argc != 4) return 2;
    auto* f = std::fopen(argv[2], "r");
    if (!f) return 2;
    auto circuit = stim::Circuit::from_file(f);
    std::fclose(f);
    size_t n = std::stoul(argv[3]);
    if (circuit.count_qubits() != n) return 2;
    auto start = std::chrono::steady_clock::now();
    stim::TableauSimulator<stim::MAX_BITWORD_WIDTH> sim(std::mt19937_64{53}, n);
    sim.safe_do_circuit(circuit);
    int z[8];
    for (size_t i=0; i<8; i++) z[i] = sim.peek_z(i*(n-1)/7);
    auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout << elapsed << " [";
    for (size_t i=0; i<8; i++) std::cout << (i ? "," : "") << z[i];
    std::cout << "]\n";
}
