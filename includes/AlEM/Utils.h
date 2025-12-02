/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#pragma once

#include "LinCore/Functions/rank.h"

#include "AlEM/Types.h"


namespace AlEM
{
    inline Polytope_T removeDependentEquations(const Polytope_T& polytope, const Value_T eps)
    {
        const auto m = polytope.constraints_count();

        std::vector<Constraint_T> constraints;
        ConstraintIndexes_T equalations;

        for (size_t i = 0; i < m; ++i)
        {
            if (polytope.types[i] == ConstraintType::EQL)
                equalations.push_back(i);
            else
                constraints.push_back(polytope[i]);
        }

        if (equalations.size() < 2)
            return polytope;

        const auto basis_subspace = polytope.subspace(equalations);
        const auto basis_rank = rank(basis_subspace.A, eps);

        size_t i = equalations.size();
        while (i-- > 0) {

            std::swap(equalations[i], equalations.back());
            const auto removed = equalations.back();
            equalations.pop_back();

            const auto subspace = polytope.subspace(equalations);
            const auto subspace_rank = rank(subspace.A, eps);
            if (subspace_rank < basis_rank)
            {
                equalations.push_back(removed);
                constraints.push_back(polytope[removed]);
            }

        }

        Polytope_T claer_polytope(constraints);
        return claer_polytope;

    }

    inline bool isAffineLine(const Polytope_T& polytope, const ConstraintIndexes_T& subspace_indexes, const Value_T& eps)
    {
        const auto n = polytope.coefficents_count();
        const auto subspace = polytope.subspace(subspace_indexes);
        return rank(subspace.A, eps) == n - 1;
    }

    inline Value_T relativeError(const Value_T true_value, const Value_T calculated_value)
    {
        const auto delta = fabs(calculated_value - true_value);
        if (true_value == 0)
            return delta;
        return delta / fabs(true_value);
    }
}