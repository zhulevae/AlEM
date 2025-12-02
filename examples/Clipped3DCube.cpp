/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#include <iostream>
#include <vector>

#include "AlEM/AlEM.h"


LinCore::Problem_T getProblem()
{
    const std::vector<LinCore::Constraint_T> constraints{
            {{1, 0, 0}, 200, LinCore::ConstraintType::LEQ},
            {{0, 1, 0}, 200, LinCore::ConstraintType::LEQ},
            {{0, 0, 1}, 200, LinCore::ConstraintType::LEQ},
            {{1, 1, 1}, 500, LinCore::ConstraintType::LEQ},
            {{-1, 0, 0}, 0, LinCore::ConstraintType::LEQ},
            {{0, -1, 0}, 0, LinCore::ConstraintType::LEQ},
            {{0, 0, -1}, 0, LinCore::ConstraintType::LEQ}
    };
    const LinCore::Vector_T c{1, 2, 3};
    const LinCore::Polytope_T polytope(constraints);
    return {polytope, c};
}


int main()
{
    MPI_Init(nullptr, nullptr);

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    const LinCore::Problem_T problem = getProblem();
    const LinCore::Point_T start_vertex{0, 0, 0};

    constexpr AlEM::Epsilons_T epsilons
    {
       .zero = 1E-11,
       .hyperplane = 1E-8,
    };

    constexpr AlEM::Parameters parameters
    {
        .lift_length = 1E+7,
        .use_gradient = false
    };

    const AlEM::Trace_T trace = alem(problem, start_vertex, epsilons, parameters);

    if (rank == 0)
    {
        const LinCore::Point_T& solution = trace.back();
        std::cout << "Solution point: " << solution << std::endl;
        std::cout << "Objective value: " << problem.objectiveF(solution) << std::endl;
    }

    MPI_Finalize();

    return 0;
}
