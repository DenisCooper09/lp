#ifndef SIMPLEX_H
#define SIMPLEX_H

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#ifndef LP_SIMPLEX_EPSILON
#define LP_SIMPLEX_EPSILON 1e-4f
#endif

#ifndef LP_SIMPLEX_API
#  if defined(LP_SIMPLEX_STATIC)
#    define LP_SIMPLEX_API static
#  elif defined(_WIN32) && defined(LP_SIMPLEX_BUILD_DLL)
#    define LP_SIMPLEX_API __declspec(dllexport)
#  elif defined(_WIN32) && defined(LP_SIMPLEX_USE_DLL)
#    define LP_SIMPLEX_API __declspec(dllimport)
#  elif defined(__GNUC__)
#    define LP_SIMPLEX_API __attribute__((visibility("default")))
#  else
#    define LP_SIMPLEX_API
#  endif
#endif

#define lp_simplex_copy_from_stack(lp, stack_tableau) \
    do { \
        for (size_t lp_simplex_i = 0; lp_simplex_i < lp.rows; ++lp_simplex_i) \
            memcpy((lp).tableau[lp_simplex_i], (stack_tableau)[lp_simplex_i], (lp).cols * sizeof(float)); \
    } while (0)

typedef struct
{
    float** tableau;
    size_t  rows, cols;

    float* objective_func;
} lp_simplex_t;

typedef struct
{
    size_t row, col;
} lp_simplex_pivot_t;

typedef struct
{
    float  objective_func_value;
    float* variables;
    size_t n_variables;
} lp_simplex_solution_t;

LP_SIMPLEX_API lp_simplex_t lp_simplex_create(size_t rows, size_t cols);
LP_SIMPLEX_API void         lp_simplex_free(lp_simplex_t* lp, const lp_simplex_solution_t* sol);
LP_SIMPLEX_API uint8_t      lp_simplex_pivot(const lp_simplex_t* lp, lp_simplex_pivot_t* pivot);
LP_SIMPLEX_API void         lp_simplex_pivot_row_normalize(const lp_simplex_t* lp, const lp_simplex_pivot_t* pivot);
LP_SIMPLEX_API void         lp_simplex_perform_row_ops(const lp_simplex_t* lp, const lp_simplex_pivot_t* pivot);
LP_SIMPLEX_API void         lp_simplex_extract_solution(const lp_simplex_t* lp, lp_simplex_solution_t* sol);
LP_SIMPLEX_API void         lp_simplex_maximise(lp_simplex_t lp, lp_simplex_solution_t* sol);

#ifdef SIMPLEX_IMPLEMENTATION

LP_SIMPLEX_API lp_simplex_t lp_simplex_create(const size_t rows, const size_t cols)
{
    lp_simplex_t lp = {.rows = rows, .cols = cols};

    lp.tableau = malloc(rows * sizeof(float*));

    for (size_t i = 0; i < rows; ++i)
    {
        lp.tableau[i] = malloc(cols * sizeof(float));
    }

    lp.objective_func = lp.tableau[0];

    return lp;
}

LP_SIMPLEX_API void lp_simplex_free(lp_simplex_t* lp, const lp_simplex_solution_t* sol)
{
    if (lp)
    {
        for (size_t i = 0; i < lp->rows; ++i)
            free(lp->tableau[i]);
        free(lp->tableau);
        lp->objective_func = 0;
    }

    if (sol)
    {
        free(sol->variables);
    }
}

LP_SIMPLEX_API uint8_t lp_simplex_pivot(const lp_simplex_t* lp, lp_simplex_pivot_t* pivot)
{
    float   min         = FLT_MAX;
    size_t  pivot_col   = -1;
    uint8_t pivot_found = 0;

    for (size_t idx = 1; idx < lp->cols - 1; ++idx)
    {
        if (lp->objective_func[idx] < min)
        {
            min       = lp->objective_func[idx];
            pivot_col = idx;
        }
    }

    if (min >= 0)
        return pivot_found;

    float        rt_min  = FLT_MAX;
    const size_t rhs_col = lp->cols - 1;

    for (size_t row = 0; row < lp->rows; ++row)
    {
        if (lp->tableau[row] == lp->objective_func)
            continue;

        if (lp->tableau[row][pivot_col] < 0)
            continue;

        const float rt = lp->tableau[row][rhs_col] / lp->tableau[row][pivot_col];
        if (rt < 0)
            continue;

        if (rt < rt_min)
        {
            rt_min      = rt;
            pivot->row  = row;
            pivot->col  = pivot_col;
            pivot_found = 1;
        }
    }

    return pivot_found;
}

LP_SIMPLEX_API void lp_simplex_pivot_row_normalize(const lp_simplex_t* lp, const lp_simplex_pivot_t* pivot)
{
    const float k = 1.f / lp->tableau[pivot->row][pivot->col];
    for (size_t col = 0; col < lp->cols; ++col)
        lp->tableau[pivot->row][col] *= k;
}

LP_SIMPLEX_API void lp_simplex_perform_row_ops(const lp_simplex_t* lp, const lp_simplex_pivot_t* pivot)
{
    for (size_t row = 0; row < lp->rows; ++row)
    {
        if (row == pivot->row || lp->tableau[row][pivot->col] == 0)
            continue;

        const float diff_0 = lp->tableau[row][pivot->col];
        for (size_t col = 0; col < lp->cols; ++col)
        {
            lp->tableau[row][col] -= diff_0 * lp->tableau[pivot->row][col];
        }
    }
}

LP_SIMPLEX_API void lp_simplex_extract_solution(const lp_simplex_t* lp, lp_simplex_solution_t* sol)
{
    sol->n_variables          = lp->cols - 2;
    sol->variables            = malloc(sol->n_variables * sizeof(float));
    sol->objective_func_value = lp->objective_func[lp->cols - 1];

    size_t var = 0;
    for (size_t col = 1; col < lp->cols - 1; ++col)
    {
        size_t var_rhs_row = 0, non_zeros = 0, ones = 0;
        for (size_t row = 1; row < lp->rows; ++row)
        {
            const float val = lp->tableau[row][col];
            if (fabsf(val) > LP_SIMPLEX_EPSILON)
            {
                ++non_zeros;
                if (fabsf(val - 1.0f) < LP_SIMPLEX_EPSILON)
                {
                    ++ones;
                    var_rhs_row = row;
                }
            }
        }

        sol->variables[var++] = ones == 1 && non_zeros == 1 ? lp->tableau[var_rhs_row][lp->cols - 1] : 0;
    }
}

LP_SIMPLEX_API void lp_simplex_maximise(const lp_simplex_t lp, lp_simplex_solution_t* sol)
{
    lp_simplex_pivot_t pivot;

    while (lp_simplex_pivot(&lp, &pivot))
    {
        lp_simplex_pivot_row_normalize(&lp, &pivot);
        lp_simplex_perform_row_ops(&lp, &pivot);
    }

    lp_simplex_extract_solution(&lp, sol);
}

#endif

#endif //SIMPLEX_H
