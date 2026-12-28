// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <cstdint>

namespace veil
{

enum class Type : uint8_t
{
    Bool = 1,
    Double = 2,
    Datey = 3,
    DateyInterval = 4,
    Durationy = 5,
    Text = 6,
    Category = 7, // Needs a domain and a largest code.
};

// A CATEGORY'S CODE 0 IS INVALID, AND THAT IS ITS PORTABLE MISSING VALUE.
//
// A category value is a code in a domain: a declared `category_domain` or a naxp. Codes 1..max are the
// categories and code 0 means no valid value. The 0 is part of each domain's own cross-platform
// definition, as it always was for a naxp, in the way a datey's invalid value lies below its range --
// it is not a sentinel the engine invents, which is what the NaN policy forbids.
//
// LIKE A DATEY'S INVALID VALUE, IT DOES NOT FOLLOW NaN's RULES. Code 0 compares as an ordinary code:
// `x == "male"` is false for it, 0 equals 0, and in an ordered domain it ranks below every category.
// `is_na` is how it is found. Plain integers and logicals still have no missing value at all.
//
// Text is not a column type. It survives only as the type of a literal a front end wrote, until
// passEncodeText resolves it against the domain it is compared with; a column of strings that was
// never encoded is left unread and refused where an expression refers to it.

}
