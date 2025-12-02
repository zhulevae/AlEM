/*
 * Project: AlEM
 * Copyright (c) 2025.
 * Author: Zhulev Alexander Eduardovich (zhulevae)
 */

#pragma once

#include <vector>

#include "LinCore/Types.h"


namespace AlEM
{
    using namespace LinCore::Types;

    using Trace_T = std::vector<Point_T>;

    struct Parameters
    {
        Value_T lift_length;
        bool use_gradient;
    };

    template<typename VT>
    struct CriterionValue
    {
        Value_T criterion;
        VT value;
    };

    struct Epsilons_T
    {
        Value_T zero;
        Value_T hyperplane;
    };

    using ConstraintIndexes_T = std::vector<size_t>;

}