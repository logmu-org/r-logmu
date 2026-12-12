// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

// THE DEFINITION OF A VARIATION TABLE'S ADDITION TO LOG MU AT ONE BIRTH AND ONE INSTANT.
//
// ONE SOURCE FOR EVERY PATH. R's `log_variation()` and the veil engine both compile this header, so
// they run the same algorithm, for the reason `lookup_log_mu.hpp` gives.
//
// A VARIATION TABLE IS ONE ENDLESS SEQUENCE OF PERIOD NODES. Node `k` is at `t0 + k * step`, for
// every whole `k`, negative as well as positive, where `step` is 1, 1/4, 1/12 or 1/60 of a year.
// Each node holds one value for each annual age. The values come from two places:
//
//   - THE BLOCK supplies nodes 0 to `blockNodeCount - 1`;
//   - THE RECURRING PATTERN supplies every other node, by the node's position within its calendar
//     year: the first node on or after the start of a year takes the pattern's first column;
//   - with no pattern, every node outside the block is nil.
//
// So there is no rule for where the block joins the pattern. Interpolation between the last node of
// the block and the node after it is the interpolation between any two nodes.
//
// INTERPOLATION IS ALONG THE LIFE, in two steps.
//
//   1. AT A NODE, the value is the blend of the two annual ages either side of the life's age at
//      that instant. An age outside the table is read at the nearest edge.
//   2. BETWEEN TWO NODES, the value is linear in time.
//
// With a step of a year this is the cohort-period interpolation of `lookup_log_mu.hpp`, where the
// weight between the two ages is the same at every node because the life ages by exactly one row
// from one node to the next. With a finer step the life ages by a fraction of a row, so THE WEIGHT
// CHANGES FROM NODE TO NODE and is worked out at each one. That is why this is a routine of its own.
//
// PLAIN MULTIPLY AND ADD, NOT `eve::fma`. This header is compiled only into translation units built
// with the package's ordinary flags, never into a SIMD tier, so every path rounds the same way
// without the fused form, and the veil core need not include EVE to read a variation.
//
// ORDINARY `inline` FUNCTIONS, NOT AN ANONYMOUS NAMESPACE, for the same reason. `lookup_log_mu.hpp`
// needs internal linkage because each SIMD tier compiles its own body of it. Every body of these is
// the same, and the engine's own inline functions call them, which internal linkage would make a
// breach of the one-definition rule.

#include <cstdint>
#include "datey.h"   // ClicksPerYear

namespace mortality
{

// A variation table as the lookup reads it. A view: it owns nothing. Both arrays are in `tx` order,
// nodes first and then ages, so `block[node * ageCount + age]`.
struct LogVariationTable
{
	// Null where the table has no block.
	const double* block;
	int blockNodeCount;

	// Null where the table has no recurring pattern. It has `ClicksPerYear / stepClicks` nodes.
	const double* recurring;

	int ageCount;
	int x0Clicks;
	int t0Clicks;
	int stepClicks;
};

struct WholeAndRemainder
{
	int64_t whole;
	int64_t remainder;
};

// Floor division, so a remainder is never negative. In 64 bits because a datey less a datey can
// pass the range of an `int`.
inline WholeAndRemainder floorDivide(int64_t value, int64_t divisor)
{
	int64_t whole = value / divisor;
	int64_t remainder = value % divisor;
	if (remainder < 0)
	{
		remainder += divisor;
		--whole;
	}
	return {whole, remainder};
}

// The value a node holds at one age row.
inline double variationNodeValue(const LogVariationTable& table, int64_t node, int64_t ageIndex)
{
	if (table.block != nullptr && node >= 0 && node < table.blockNodeCount)
	{
		return table.block[node * table.ageCount + ageIndex];
	}
	if (table.recurring == nullptr)
	{
		return 0.0;
	}

	const int64_t nodeClicks = table.t0Clicks + node * static_cast<int64_t>(table.stepClicks);
	const int64_t withinYear = floorDivide(nodeClicks, ClicksPerYear).remainder;
	return table.recurring[(withinYear / table.stepClicks) * table.ageCount + ageIndex];
}

// The two annual ages either side of the life's age at one node, blended.
inline double variationAtNode(const LogVariationTable& table, int64_t birthClicks, int64_t node)
{
	const int64_t nodeClicks = table.t0Clicks + node * static_cast<int64_t>(table.stepClicks);
	const WholeAndRemainder age = floorDivide(nodeClicks - birthClicks - table.x0Clicks, ClicksPerYear);

	if (age.whole < 0)
	{
		return variationNodeValue(table, node, 0);
	}
	if (age.whole >= table.ageCount - 1)
	{
		return variationNodeValue(table, node, table.ageCount - 1);
	}

	const double younger = variationNodeValue(table, node, age.whole);
	const double older = variationNodeValue(table, node, age.whole + 1);
	const double weight = static_cast<double>(age.remainder) / static_cast<double>(ClicksPerYear);
	return younger + weight * (older - younger);
}

// Parameters are 64-bit because the engine's clicks are. A caller holding `int`s widens them.
inline double interpolatedLogVariation(const LogVariationTable& table, int64_t birthClicks, int64_t tClicks)
{
	const WholeAndRemainder instant = floorDivide(tClicks - table.t0Clicks, table.stepClicks);

	const double now = variationAtNode(table, birthClicks, instant.whole);
	const double next = variationAtNode(table, birthClicks, instant.whole + 1);
	const double weight = static_cast<double>(instant.remainder) / static_cast<double>(table.stepClicks);
	return now + weight * (next - now);
}

} // namespace mortality
