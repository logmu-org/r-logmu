// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <cstdint>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace veil
{

// The set of codes a category value can take: a declared `category_domain`, or a naxp.
//
// Codes 1..size are the categories and code 0 is invalid. A categorical may label its codes and may
// order them; without labels the text of code i is its plain decimal digits. A naxp is identified by
// its pattern, and is never ordered.
//
// EQUALITY IS BY CONTENT, so two domains built separately -- in two datasets of a batch, or on two
// platforms -- are the same domain when they agree on everything here. A front end's name for a
// domain is no part of it.
struct CategoryDomain final
{
    int32_t size = 0;
    std::vector<std::string> labels;   // Empty for an unlabelled domain.
    std::vector<int32_t> sortedCodes;  // Every code 1..size once, lowest first; empty if unordered.
    std::string naxpPattern;           // Non-empty for a naxp, in which case nothing above but `size` is set.

    bool isNaxp() const noexcept { return !this->naxpPattern.empty(); }
    bool isOrdered() const noexcept { return !this->sortedCodes.empty(); }

    bool operator==(const CategoryDomain& other) const = default;
};

namespace detail
{

// The code an unlabelled domain writes as `text`, or none. Only the canonical form counts -- plain
// ASCII digits with no sign, no grouping and no leading zero -- so "07" and "7.0" are not code 7.
inline std::optional<int32_t> unlabelledCode(std::string_view text, int32_t size)
{
    if (text.empty() || text.size() > 10 || text[0] == '0') { return std::nullopt; }
    int64_t value = 0;
    for (const char digit : text)
    {
        if (digit < '0' || digit > '9') { return std::nullopt; }
        value = value * 10 + (digit - '0');
    }
    if (value > size) { return std::nullopt; }
    return static_cast<int32_t>(value);
}

} // namespace detail

// The domains of one crossing, addressed by id.
//
// FILLED AT THE BOUNDARY AND CONST WHILE A CALCULATION RUNS. The front end adds the domain of every
// encoded column, and of every encoded literal and map it ingests, before any pass reads the table;
// nothing touches it from a worker.
//
// FIND-OR-ADD BY CONTENT, so a domain reaching the table from two columns, or from a column and a map,
// gets one id. That is what lets `ifelse(.i$smoker, .i$sex, .i$spouse_sex)` type: both columns are
// in one domain because their content agrees, not because anything reconciled them.
//
// A NAXP'S TEXT IS ENCODED BY THE FRONT END. Turning text into a naxp code means parsing it against
// the pattern, which is the naxp library's job. Each front end already has that library on its own
// platform, so it supplies the encoder here rather than the core carrying a copy of it. It is called
// only while compiling, to resolve a literal a user wrote.
class DomainTable final
{
public:
    using NaxpEncoder = std::function<std::optional<int32_t>(const std::string& pattern, const std::string& text)>;

    int add(CategoryDomain domain)
    {
        for (size_t id = 0; id < this->domains.size(); ++id)
        {
            if (this->domains[id] == domain) { return static_cast<int>(id); }
        }
        this->domains.push_back(std::move(domain));
        return static_cast<int>(this->domains.size() - 1);
    }

    const CategoryDomain& at(int id) const
    {
        if (id < 0 || static_cast<size_t>(id) >= this->domains.size())
        {
            throw std::out_of_range("veil: no category domain has this id.");
        }
        return this->domains[static_cast<size_t>(id)];
    }

    size_t size() const noexcept { return this->domains.size(); }

    void setNaxpEncoder(NaxpEncoder encoder) { this->naxpEncoder = std::move(encoder); }

    // The code `text` names in domain `id`, or none where it names no category. Code 0 is never an
    // answer: text that names nothing is a question for the caller, not a value.
    std::optional<int32_t> codeOf(int id, const std::string& text) const
    {
        const CategoryDomain& domain = this->at(id);
        if (domain.isNaxp())
        {
            if (!this->naxpEncoder)
            {
                throw std::runtime_error("veil: no naxp encoder was supplied, so naxp text cannot be "
                                         "compared with a naxp value.");
            }
            const std::optional<int32_t> code = this->naxpEncoder(domain.naxpPattern, text);
            if (!code.has_value() || *code <= 0) { return std::nullopt; }
            return code;
        }
        if (domain.labels.empty()) { return detail::unlabelledCode(text, domain.size); }
        for (size_t i = 0; i < domain.labels.size(); ++i)
        {
            if (domain.labels[i] == text) { return static_cast<int32_t>(i + 1); }
        }
        return std::nullopt;
    }

    // How a code is shown in a diagnostic. Never called while calculating.
    std::string textOf(int id, int64_t code) const
    {
        const CategoryDomain& domain = this->at(id);
        if (code == 0) { return "<invalid (0)>"; }
        if (!domain.isNaxp() && !domain.labels.empty() && code > 0
            && static_cast<size_t>(code) <= domain.labels.size())
        {
            return domain.labels[static_cast<size_t>(code - 1)];
        }
        return std::to_string(code);
    }

    // A one-line description of a domain, for a message: its first few labels, or its pattern.
    std::string describe(int id) const
    {
        const CategoryDomain& domain = this->at(id);
        if (domain.isNaxp()) { return "the naxp " + domain.naxpPattern; }
        if (domain.labels.empty()) { return "codes 1 to " + std::to_string(domain.size); }
        std::string text = "categories ";
        const size_t shown = domain.labels.size() < 6 ? domain.labels.size() : 6;
        for (size_t i = 0; i < shown; ++i)
        {
            if (i != 0) { text += ", "; }
            text += domain.labels[i];
        }
        if (shown < domain.labels.size()) { text += ", ..."; }
        return text;
    }

    // The rank of each code of an ordered domain, indexed by code: code 0 ranks 0, below every
    // category, and the categories rank 1..size in the domain's order.
    std::vector<double> ranks(int id) const
    {
        const CategoryDomain& domain = this->at(id);
        if (!domain.isOrdered()) { throw std::logic_error("veil: an unordered domain has no ranks."); }
        std::vector<double> rank(static_cast<size_t>(domain.size) + 1, 0.0);
        for (size_t position = 0; position < domain.sortedCodes.size(); ++position)
        {
            rank[static_cast<size_t>(domain.sortedCodes[position])] = static_cast<double>(position + 1);
        }
        return rank;
    }

private:
    std::vector<CategoryDomain> domains;
    NaxpEncoder naxpEncoder;
};

} // namespace veil
