// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include "veil/Type.hpp"

namespace veil
{

// The id of a category domain in the crossing's DomainTable, or none for every other type.
constexpr int noDomain = -1;

// A base type plus what a category needs to be told apart from another category.
//
// A CATEGORY CARRIES ITS DOMAIN BY ID, NOT BY CONTENT. A TypeFull is a small value copied onto every
// node and compared with `==`, so a domain's labels have no place in it. The id indexes the crossing's
// DomainTable, which merges domains equal in content, so "same domain" is a comparison of two integers.
//
// `max` IS A CATEGORY'S LARGEST CODE, INCLUSIVE. Codes run 0..max, where 0 is invalid and 1..max are
// the categories. Inclusive rather than one past the end because a naxp's codes may reach
// 2^31 - 1, which one past the end would overflow.
class TypeFull final
{
public:
    const Type type;
    const int max;
    const int domain;

private:
    constexpr TypeFull(Type type, int max = 0, int domain = noDomain)
        : type(type), max(max), domain(domain) {}

public:
    static constexpr TypeFull createBool() { return TypeFull(Type::Bool); }
    static constexpr TypeFull createDouble() { return TypeFull(Type::Double); }
    static constexpr TypeFull createDatey() { return TypeFull(Type::Datey); }
    static constexpr TypeFull createDateyInterval() { return TypeFull(Type::DateyInterval); }
    static constexpr TypeFull createDurationy() { return TypeFull(Type::Durationy); }
    static constexpr TypeFull createText() { return TypeFull(Type::Text); }
    static constexpr TypeFull createCategory(int domain, int largestCode)
    {
        return TypeFull(Type::Category, largestCode, domain);
    }

    constexpr bool operator==(const TypeFull& other) const = default;
};

}
