/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#pragma once

#include <limits>
#include <stdexcept>

#include "LinCore/Functions/euclideanNorm.h"
#include "LinCore/Functions/obliqueProjection.h"
#include "LinCore/Functions/isPointBelongTo.h"
#include "LinCore/Functions/inverse.h"

#include "AlEM/Types.h"


namespace AlEM
{

    inline Point_T jumpingOnPolytope(const Polytope_T& polytope, const Point_T& x, const Vector_T& d, const Epsilons_T& eps)
    {
        Point_T min_projection(x.size(), 0);
        Value_T min_length = std::numeric_limits<Value_T>::max();

        for (size_t i = 0; i < polytope.constraints_count(); ++i)
        {
            if (polytope.types[i] == ConstraintType::EQL)
                continue;

            const auto a = polytope.A[i];
            const auto b = polytope.b[i];
            const auto type = polytope.types[i];

            const auto value = a.dot(d) / (euclideanNorm(a) * euclideanNorm(d));

            // Check vector 'd' is parallel hyperplane or looks inside of half-space
            if (value < eps.zero)
                continue;

            if(isPointBelongToHyperplane(a, b, x, eps.hyperplane))
                return x;

            if(isPointBelongToHalfspace(a, b, x, eps.hyperplane))
            {
                const auto projection = obliqueProjection(a, b, d, x);
                const auto length = euclideanNorm(projection);
                if (min_length > length)
                {
                    min_projection = projection;
                    min_length = length;
                }
                continue;
            }

            throw std::runtime_error("Jump outside of polytope");
        }

        return x + min_projection;
    }


    /**
     * Direct orthogonal projection
     *
     * Murty K.G. Computational and Algorithmic Linear Algebra and n-Dimensional Geometry.
     * Singapore: World Scientific, 2011. xxi, 552 p. DOI: https://doi.org/10.1142/8261
     * p. 361, Nearest Point When S = {x : Ax = b}
     *
     * @param A Coefficients matrix
     * @param b Bias vector
     * @param x Point for building a projection
     *
     * @return Orthogonal projection
     */
    inline Vector_T directOrthogonalProjection(const Matrix_T& A, const Vector_T& b, const Point_T& x)
    {
        const Matrix_T inv = inverse(A.dot(A.T()));
        const Vector_T value = A.dot(x) - b;
        return x - A.T().dot(inv).dot(value);
    }

    inline Vector_T directOrthogonalProjectionOntoSubspace(const Polytope_T& polytope, const ConstraintIndexes_T& subspace, const Point_T& x)
    {
        const auto n = polytope.coefficents_count();
        const auto m = subspace.size();
        Matrix_T A(m, n);
        Vector_T b(m);
        for (size_t i = 0; i < m; i++)
        {
            const auto& constraint = polytope[subspace[i]];
            A[i] = constraint.a;
            b[i] = constraint.b;
        }
        return directOrthogonalProjection(A, b, x);
    }


}