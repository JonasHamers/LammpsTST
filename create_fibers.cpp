#include <cstdio>
#include <stdexcept>

#include "ecm.hpp"

int main(int argc, char **argv)
{
    const char *params_path = argc > 1 ? argv[1] : "params.txt";

    try {
        ECM ecm(params_path);
        return 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
}
