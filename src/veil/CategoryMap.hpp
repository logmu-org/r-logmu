// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "veil/ScalarValue.hpp"
#include "veil/TypeFull.hpp"

namespace veil
{

// Names a map within the block that owns it, as TableId names a mortality table.
using MapId = uint32_t;

// A map from the codes of one category domain to values: `oac(.i$postcode)` once the front end has
// read the map out of its own representation.
//
// TWO STORAGE FORMS, ONE MEANING. A map from a naxp lists a few thousand of perhaps billions of codes,
// so it is SPARSE: sorted keys with their values alongside, and `undefined` for everything else. A map
// from a declared categorical is DENSE: a value for every code 0..size, indexed by code, with
// `undefined` already written into the unlisted places. Which form a map takes is the front end's
// choice and changes nothing a lookup returns.
//
// `undefined` IS ALWAYS REACHED, because code 0 is invalid and may arrive from any source. It is the
// value for code 0 and for every unlisted code alike.
//
// The values hold whatever the map's value type is -- a double, a bool, or a category code of another
// domain -- in the form the interpreter's registers hold that type. A struct never reaches here: the
// front end projects a struct-valued map onto one field before it crosses.
struct CategoryMap final
{
    int keyDomain = noDomain;
    TypeFull valueType = TypeFull::createDouble();
    bool dense = false;
    std::vector<int32_t> keys;       // Sorted, unique and never 0; empty for a dense map.
    std::vector<ScalarValue> values; // Parallel to `keys`, or indexed by code for a dense map.
    ScalarValue undefined = 0.0;

    // The value for one code. Code 0, a code beyond a dense map's end, and any code a sparse map does
    // not list all take `undefined`.
    const ScalarValue& lookUp(int64_t code) const
    {
        if (this->dense)
        {
            if (code < 0 || static_cast<uint64_t>(code) >= this->values.size()) { return this->undefined; }
            return this->values[static_cast<size_t>(code)];
        }
        const auto found = std::lower_bound(this->keys.begin(), this->keys.end(), code,
            [](int32_t key, int64_t target) { return static_cast<int64_t>(key) < target; });
        if (found == this->keys.end() || *found != code) { return this->undefined; }
        return this->values[static_cast<size_t>(found - this->keys.begin())];
    }

    // Whether the map is internally consistent: its values and its undefined all hold the storage its
    // value type calls for, and a sparse map's keys are sorted, unique and non-zero.
    bool isWellFormed() const
    {
        const ScalarValue expected = zeroValueOf(this->valueType);
        if (this->undefined.index() != expected.index()) { return false; }
        for (const ScalarValue& value : this->values)
        {
            if (value.index() != expected.index()) { return false; }
        }
        if (this->dense) { return this->keys.empty(); }
        if (this->keys.size() != this->values.size()) { return false; }
        for (size_t i = 0; i < this->keys.size(); ++i)
        {
            if (this->keys[i] <= 0) { return false; }
            if (i > 0 && this->keys[i] <= this->keys[i - 1]) { return false; }
        }
        return true;
    }
};

} // namespace veil
