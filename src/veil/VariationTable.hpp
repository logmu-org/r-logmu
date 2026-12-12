// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>
#include "datey.h" // ClicksPerYear, isValidDatey
#include "mortality/lookup_log_variation.hpp"
#include "veil/TimeGrid.hpp"

namespace veil
{

// An age-period table of additions to log mu, on a period grid of 1, 1/4, 1/12 or 1/60 of a year.
//
// It holds a block of known values, an annually recurring pattern, or both. Each is held in the
// source matrix's own column-major order, so `block[age + node * ageCount]`, with `age` counted from
// `x0` and `node` from `t0`. An empty vector means that part is absent.
//
// `x0` is a durationy (the youngest age) and `t0` a datey (the first period node), both in clicks.
// What the values mean, and how the block and the pattern make one sequence of nodes, is set out in
// `mortality/lookup_log_variation.hpp`, which is the one definition of the lookup.
struct VariationTable final
{
	std::vector<double> block;
	std::vector<double> recurring;
	uint32_t ageCount = 0;
	uint32_t blockNodeCount = 0;
	int x0Clicks = 0;
	int t0Clicks = 0;
	int stepClicks = ClicksPerYear;

	bool isWellFormed() const noexcept
	{
		if (this->ageCount == 0 || this->stepClicks <= 0 || ClicksPerYear % this->stepClicks != 0)
		{
			return false;
		}
		const size_t nodesPerYear = static_cast<size_t>(ClicksPerYear / this->stepClicks);
		const bool blockFits = this->block.size() == static_cast<size_t>(this->ageCount) * this->blockNodeCount;
		const bool recurringFits = this->recurring.empty()
			|| this->recurring.size() == static_cast<size_t>(this->ageCount) * nodesPerYear;
		return blockFits && recurringFits && !(this->block.empty() && this->recurring.empty());
	}
};

// A variation table one block reads, identified by its position in that block's own list.
using VariationId = uint32_t;

// The addition to log mu for one individual at slots [first, slots) of their time grid, written to
// the same slots of `result`.
//
// ONE LOOKUP PER SLOT, each blending two ages at two nodes. Nothing is kept from one slot to the
// next. A variation's nodes are close together, so a lifeline crosses many of them, and what could
// be shared between neighbouring slots is one node's blend.
//
// THE BIRTH IS CHECKED, AND EACH INSTANT, for the reason `logMuAlongGrid` gives: an age outside the
// table is read at its edge, so a missing birth date would come back as a plausible value for the
// wrong age.
inline void logVariationAlongGrid(
	const VariationTable& table, int64_t birthClicks, const TimeGrid& grid, int first, int slots,
	double* result)
{
	if (slots <= first)
	{
		return;
	}
	if (!isValidDatey(birthClicks))
	{
		throw std::runtime_error("veil: a birth date is missing, or outside the calendar, so a "
								 "variation cannot be looked up.");
	}

	const mortality::LogVariationTable view{
		table.block.empty() ? nullptr : table.block.data(),
		static_cast<int>(table.blockNodeCount),
		table.recurring.empty() ? nullptr : table.recurring.data(),
		static_cast<int>(table.ageCount),
		table.x0Clicks, table.t0Clicks, table.stepClicks};

	for (int slot = first; slot < slots; ++slot)
	{
		const int64_t tClicks = grid.clicksAt(slot);
		if (!isValidDatey(tClicks))
		{
			throw std::runtime_error("veil: a variation lookup was asked for an instant outside the calendar.");
		}
		result[slot] = mortality::interpolatedLogVariation(view, birthClicks, tClicks);
	}
}

} // namespace veil
