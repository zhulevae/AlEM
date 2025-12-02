/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#pragma once

#include  <optional>

#include "TwiddlePlusPlus/TwiddleIterator.h"

#include "AlEM/Types.h"


namespace AlEM
{
    class SubspaceIndexesIterator
    {

    protected:
        using InnerIter = TwiddlePlusPlus::TwiddleIterator<ConstraintIndexes_T>;

        ConstraintIndexes_T equalations;
        std::optional<InnerIter> inequalation_combinations;

    public:

        static SubspaceIndexesIterator create(const Polytope_T& polytope, const size_t subspace_dim, const Point_T& x, const Value_T& eps)
        {
            const auto m = polytope.constraints_count();
            ConstraintIndexes_T equalations;
            ConstraintIndexes_T inequalations;
            for (size_t i = 0; i < m; ++i)
            {
                const auto& constraint = polytope[i];
                if (constraint.type == ConstraintType::EQL)
                    equalations.push_back(i);
                else if (isPointBelongToHyperplane(constraint.a, constraint.b, x, eps))
                    inequalations.push_back(i);
            }
            const auto inq_in_subspace = static_cast<long long int>(subspace_dim - equalations.size());
            if (inq_in_subspace == 0)
                return SubspaceIndexesIterator(equalations, {}, 0);
            return SubspaceIndexesIterator(equalations, inequalations, inq_in_subspace);
        }

        explicit SubspaceIndexesIterator(const ConstraintIndexes_T& equalations): equalations(equalations){}

        explicit SubspaceIndexesIterator(
            const ConstraintIndexes_T& equalations,
            const ConstraintIndexes_T& inequalations,
            const long long int inequalations_count
        ):
                equalations(equalations),
                inequalation_combinations(
                    std::in_place,
                    inequalations,
                    inequalations_count
                ){}

        [[nodiscard]] size_t size() const
        {
            if (inequalation_combinations.has_value())
                return inequalation_combinations->size();
            return 1;
        }

        ConstraintIndexes_T operator[](const size_t index)
        {
            auto result = equalations;

            if (inequalation_combinations.has_value())
            {
                auto combination = inequalation_combinations->operator[](index);
                result.insert(result.end(), combination.begin(), combination.end());
            }

            return result;
        }

    };


    inline SubspaceIndexesIterator getLinesIterator(const Polytope_T& polytope, const Point_T& vertex, const Value_T& eps)
    {
        const auto n = polytope.coefficents_count();
        return SubspaceIndexesIterator::create(polytope, n - 1, vertex, eps);
    }

}