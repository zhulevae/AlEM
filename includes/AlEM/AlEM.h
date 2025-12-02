/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#pragma once

#include <limits>

#include "mpi.h"

#include "LinCore/Functions/makeLike.h"
#include "LinCore/Functions/pointToDistances.h"

#include "AlEM/Types.h"
#include "AlEM/Utils.h"
#include "AlEM/Projections.h"
#include "AlEM/SubspaceIteration.h"


namespace AlEM
{

    inline Trace_T alem(const Problem_T& problem, const Point_T& vertex, const Epsilons_T& eps, const Parameters& params)
    {
        int world_size, rank;
        MPI_Comm_size(MPI_COMM_WORLD, &world_size);
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);

        Polytope_T polytope = problem.polytope;
        polytope = removeDependentEquations(polytope, eps.zero);

        const auto lift_vector = makeLike(problem.c, params.lift_length);

        Point_T v = vertex;
        const auto v_size = static_cast<int>(v.size());

        Value_T criterion = problem.objectiveF(v);
        CriterionValue<Point_T> global_best_vertex{criterion, v};

        Trace_T trace;

        while (true)
        {

            trace.push_back(v);

            Point_T lifted_v = v + lift_vector;
            auto lines = getLinesIterator(polytope, v, eps.hyperplane);
            const auto lines_count = lines.size();

            criterion = params.use_gradient ? 0 : criterion;
            CriterionValue<Point_T> local_best_vertex{criterion, v};

            for (size_t i = rank; i < lines_count; i += world_size)
            {
                ConstraintIndexes_T line = lines[i];

                if (!isAffineLine(polytope, line, eps.zero))
                    continue;

                Point_T w = directOrthogonalProjectionOntoSubspace(polytope, line, lifted_v);

                Vector_T d = w - v;
                if (problem.objectiveF(w) < problem.objectiveF(v))
                    d *= -1;

                const auto norm_d = euclideanNorm(d);

                if(norm_d < eps.zero)
                    continue;

                Point_T v_next = jumpingOnPolytope(polytope, v, d, eps);

                if (pointToPointDistance(v, v_next) < eps.zero)
                    criterion = -std::numeric_limits<Value_T>::max();
                else if (params.use_gradient)
                    criterion = problem.objectiveF(v + d / euclideanNorm(d));
                else
                    criterion = problem.objectiveF(v_next);

                if (criterion > local_best_vertex.criterion)
                    local_best_vertex = {criterion, v_next};

            }

            v = local_best_vertex.value;
            criterion = problem.objectiveF(v);

            CriterionValue<int> criterion_rank{criterion, rank};
            CriterionValue<int> best_criterion_rank{};

            MPI_Allreduce(&criterion_rank, &best_criterion_rank, 1, MPI_DOUBLE_INT, MPI_MAXLOC, MPI_COMM_WORLD);
            MPI_Bcast(std::begin(v), v_size, MPI_DOUBLE, best_criterion_rank.value, MPI_COMM_WORLD);
            criterion = best_criterion_rank.criterion;

            const auto error = relativeError(global_best_vertex.criterion, criterion);

            if (error < eps.zero)
                return trace;

            global_best_vertex = {criterion, v};

        }

    }
}