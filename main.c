#include <stdio.h>

#define SIMPLEX_IMPLEMENTATION
#include "simplex.h"

const float LP[4][7] = {
    {1, -1, -.8f, 0, 0, 0, 0},
    {0, 1, 1, 1, 0, 0, 1000},
    {0, 2, 1, 0, 1, 0, 1500},
    {0, 3, 2, 0, 0, 1, 2400},
};

int main(void)
{
    lp_simplex_t lp = lp_simplex_create(4, 7);
    lp_simplex_copy_from_stack(lp, LP);

    lp_simplex_solution_t solution;
    lp_simplex_maximise(lp, &solution);

    printf("%f\n", solution.objective_func_value);
    for (size_t i = 0; i < solution.n_variables; ++i)
        printf("%f\n", solution.variables[i]);

    lp_simplex_free(&lp, &solution);

    return 0;
}
