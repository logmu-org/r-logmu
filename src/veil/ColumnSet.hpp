// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#include "veil/ColumnView.hpp"
#include "veil/TypeFull.hpp"

namespace veil
{

// The referenced columns of ONE dataset, ready to read.
//
// A batch may span several datasets, so a batch holds one of these per dataset it touches. What it
// does NOT hold is the DomainTable: domain ids are scoped to the whole crossing, so that a domain
// means the same thing in every calculation and in every dataset.
//
// The set owns the columns it had to convert -- bools, which R holds as int32, doubles that R held as
// integers, and category codes, which are copied out of whatever integer form the front end holds them in -- and merely views the
// ones that needed no copy.
// Owned blocks are held by unique_ptr rather than inline, so a view keeps pointing at the same
// address when the set grows.
//
// LIFETIME: viewed columns point into memory the set does not own, so whatever supplied them (in R's
// case, the protected SEXPs) must outlive the set.
class ColumnSet final
{
public:
    // A column needing no copy: the block is somebody else's, and must outlive this set.
    ColumnId addView(std::string name, TypeFull type, const void* data, size_t count)
    {
        return this->add(std::move(name), ColumnView(type, data, count));
    }

    // R's int32 logicals, converted to standard 1-byte bools.
    ColumnId addBools(std::string name, std::unique_ptr<bool[]> values, size_t count)
    {
        const bool* data = values.get();
        this->ownedBools.push_back(std::move(values));
        return this->add(std::move(name), ColumnView(TypeFull::createBool(), data, count));
    }

    // R's integers, converted to doubles.
    ColumnId addDoubles(std::string name, std::unique_ptr<double[]> values, size_t count)
    {
        const double* data = values.get();
        this->ownedDoubles.push_back(std::move(values));
        return this->add(std::move(name), ColumnView(TypeFull::createDouble(), data, count));
    }

    // A column of category codes in one domain: a declared categorical or a naxp. `type` carries the
    // domain and the largest code, and every value has already been checked to lie in 0..max.
    ColumnId addCodes(std::string name, std::unique_ptr<int32_t[]> values, size_t count, TypeFull type)
    {
        if (type.type != Type::Category)
        {
            throw std::logic_error("veil: only a category column holds codes.");
        }
        const int32_t* data = values.get();
        this->ownedCodes.push_back(std::move(values));
        return this->add(std::move(name), ColumnView(type, data, count));
    }

    std::optional<ColumnId> find(std::string_view name) const
    {
        for (size_t i = 0; i < this->names.size(); ++i)
        {
            if (this->names[i] == name) { return static_cast<ColumnId>(i); }
        }
        return std::nullopt;
    }

    const ColumnView& at(ColumnId id) const { return this->views[id]; }
    const std::string& name(ColumnId id) const { return this->names[id]; }

    size_t size() const noexcept { return this->views.size(); }

    // Every column of a dataset is the same length, so this is the individual count.
    size_t recordCount() const noexcept { return this->views.empty() ? 0 : this->views.front().count; }

private:
    ColumnId add(std::string name, ColumnView view)
    {
        if (!this->views.empty() && view.count != this->recordCount())
        {
            throw std::logic_error("veil: a dataset's columns must all be the same length.");
        }
        if (this->find(name).has_value())
        {
            throw std::logic_error("veil: a dataset cannot have two columns of the same name.");
        }

        this->names.push_back(std::move(name));
        this->views.push_back(view);
        return static_cast<ColumnId>(this->views.size() - 1);
    }

    std::vector<std::string> names;
    std::vector<ColumnView> views;
    std::vector<std::unique_ptr<bool[]>> ownedBools;
    std::vector<std::unique_ptr<double[]>> ownedDoubles;
    std::vector<std::unique_ptr<int32_t[]>> ownedCodes;
};

} // namespace veil
