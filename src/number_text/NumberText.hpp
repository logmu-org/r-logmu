// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

// A double written as text, identically on every platform and in every locale.
//
// The digits are the shortest that identify the double: the fewest significant
// decimal digits such that a correctly rounding reader recovers exactly the
// same double and, where several strings of that length would do, the one
// closest to the double's true value (a tie going to the even last digit).
// These are the digits C++17's shortest `std::to_chars`, Python's `repr`,
// .NET's default `double.ToString()` and JavaScript's number-to-string all
// produce, so another platform needs to reproduce only the layout below.
//
// `std::to_chars` itself is not used. Apple's libc++ marks its floating-point
// overloads unavailable below macOS 13.3, and CRAN still builds for macOS 11.
// The digits are found here with exact integer arithmetic instead, which is
// slow by the standards of Ryu or Dragonbox (microseconds, not nanoseconds)
// and far simpler to show correct. Nothing in this file depends on the locale,
// on the C library's number formatting or on R.
//
// Layout, as set out in the logmu library design note:
//  - zero is `0`, and negative zero is `0` with a minus sign, so that the two
//    zeros have different texts as every other pair of doubles does;
//  - plain notation when the scientific exponent is from -6 to 14 inclusive,
//    so `0.015`, `2`, `1500000`, `0.000001`;
//  - otherwise `1.5e-7` or `2e15`: a lower-case `e`, no plus sign and no
//    leading zeros in the exponent;
//  - a whole number has no decimal point;
//  - the decimal mark is always a full stop;
//  - a minus sign, on the number or on the exponent, is the true minus U+2212
//    (as UTF-8) unless the caller asks for the ASCII hyphen-minus.

#include <array>
#include <bit>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>

namespace number_text
{

namespace detail
{

// An unsigned integer of fixed capacity, held as 32-bit limbs with the least
// significant first. Every operation that could exceed the capacity throws, so
// an overflow can never pass silently into a wrong digit.
class BigUnsigned
{
public:
	// 1,280 bits. The largest value `shortestDecimal()` forms is below 2^1140.
	static constexpr std::size_t LimbCount = 40;

	explicit BigUnsigned(std::uint64_t value)
	{
		limbs[0] = static_cast<std::uint32_t>(value);
		limbs[1] = static_cast<std::uint32_t>(value >> 32);
	}

	void multiplyBySmall(std::uint32_t factor)
	{
		std::uint64_t carry = 0;
		for (std::uint32_t& limb : limbs)
		{
			const std::uint64_t product = static_cast<std::uint64_t>(limb) * factor + carry;
			limb = static_cast<std::uint32_t>(product);
			carry = product >> 32;
		}
		if (carry != 0) { throwOverflow(); }
	}

	void multiplyByPowerOfTen(int power)
	{
		constexpr std::uint32_t TenToTheNinth = 1'000'000'000;
		for (; power >= 9; power -= 9) { multiplyBySmall(TenToTheNinth); }
		for (; power > 0; --power) { multiplyBySmall(10); }
	}

	void shiftLeft(int bitCount)
	{
		if (bitLength() + bitCount > static_cast<int>(LimbCount * 32)) { throwOverflow(); }
		const std::size_t limbShift = static_cast<std::size_t>(bitCount / 32);
		const int bitShift = bitCount % 32;
		for (std::size_t target = LimbCount; target-- > 0;)
		{
			std::uint32_t limb = 0;
			if (target >= limbShift)
			{
				const std::size_t source = target - limbShift;
				limb = limbs[source] << bitShift;
				if (bitShift != 0 && source > 0) { limb |= limbs[source - 1] >> (32 - bitShift); }
			}
			limbs[target] = limb;
		}
	}

	void add(const BigUnsigned& other)
	{
		std::uint64_t carry = 0;
		for (std::size_t index = 0; index < LimbCount; ++index)
		{
			const std::uint64_t sum = static_cast<std::uint64_t>(limbs[index]) + other.limbs[index] + carry;
			limbs[index] = static_cast<std::uint32_t>(sum);
			carry = sum >> 32;
		}
		if (carry != 0) { throwOverflow(); }
	}

	// Requires `*this >= other`.
	void subtract(const BigUnsigned& other)
	{
		std::uint64_t borrow = 0;
		for (std::size_t index = 0; index < LimbCount; ++index)
		{
			const std::uint64_t taken = static_cast<std::uint64_t>(other.limbs[index]) + borrow;
			borrow = limbs[index] < taken ? 1 : 0;
			limbs[index] = static_cast<std::uint32_t>(limbs[index] - taken);
		}
		if (borrow != 0) { throw std::logic_error("number_text: negative difference."); }
	}

	friend std::strong_ordering operator<=>(const BigUnsigned& left, const BigUnsigned& right) noexcept
	{
		for (std::size_t index = LimbCount; index-- > 0;)
		{
			if (left.limbs[index] != right.limbs[index]) { return left.limbs[index] <=> right.limbs[index]; }
		}
		return std::strong_ordering::equal;
	}

	friend bool operator==(const BigUnsigned& left, const BigUnsigned& right) noexcept
	{
		return left.limbs == right.limbs;
	}

private:
	int bitLength() const noexcept
	{
		for (std::size_t index = LimbCount; index-- > 0;)
		{
			if (limbs[index] != 0) { return static_cast<int>(index * 32) + std::bit_width(limbs[index]); }
		}
		return 0;
	}

	[[noreturn]] static void throwOverflow()
	{
		throw std::overflow_error("number_text: integer capacity exceeded.");
	}

	std::array<std::uint32_t, LimbCount> limbs{};
};

}  // namespace detail

// `digits * 10^exponent`, where `digits` does not end in a zero.
struct ShortestDecimal
{
	std::uint64_t digits;
	int exponent;
};

// The shortest decimal that identifies `value`, which must be finite and
// greater than zero.
//
// With m the 53-bit mantissa and e the binary exponent, the double is m * 2^e
// and every real number strictly between its two neighbouring midpoints reads
// back to it. The midpoints themselves read back to it exactly when m is even,
// which is IEEE 754's round-half-to-even. Below a power of two the doubles are
// twice as dense, so there the lower midpoint is half as far away.
//
// Everything is held as an exact integer over a common denominator `unit`:
// `remainder / unit` is what is left of the value after the digits taken so
// far, and `gapBelow / unit` and `gapAbove / unit` are the distances to the
// two midpoints. Each pass takes one more digit by repeated subtraction and
// asks whether the value cut off there (the floor candidate) or that plus one
// in the last place (the ceiling candidate) lies inside the midpoints. The
// first digit count at which either does is the shortest, because any decimal
// of that many digits inside the interval is one of those two candidates.
inline ShortestDecimal shortestDecimal(double value)
{
	if (!std::isfinite(value) || !(value > 0.0))
	{
		throw std::invalid_argument("number_text: the value must be finite and greater than zero.");
	}

	constexpr std::uint64_t ImplicitBit = std::uint64_t{1} << 52;
	const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
	const std::uint64_t fraction = bits & (ImplicitBit - 1);
	const int biasedExponent = static_cast<int>((bits >> 52) & 0x7FF);
	const bool isSubnormal = biasedExponent == 0;
	const std::uint64_t mantissa = isSubnormal ? fraction : (fraction | ImplicitBit);
	const int binaryExponent = (isSubnormal ? 1 : biasedExponent) - 1075;

	const bool boundsAreInside = mantissa % 2 == 0;
	const bool lowerGapIsHalved = fraction == 0 && biasedExponent > 1;

	// In units of 2^(binaryExponent - 2) the value is 4m, the midpoint above is
	// 2 away and the midpoint below is 2 away, or 1 where the gap is halved.
	const int quarterExponent = binaryExponent - 2;
	detail::BigUnsigned remainder(4 * mantissa);
	detail::BigUnsigned gapBelow(lowerGapIsHalved ? 1 : 2);
	detail::BigUnsigned gapAbove(2);
	detail::BigUnsigned unit(1);
	if (quarterExponent >= 0)
	{
		remainder.shiftLeft(quarterExponent);
		gapBelow.shiftLeft(quarterExponent);
		gapAbove.shiftLeft(quarterExponent);
	}
	else
	{
		unit.shiftLeft(-quarterExponent);
	}

	// Scale by a power of ten so that 1 <= remainder / unit < 10. The estimate
	// is floor(floor(log2 value) * log10 2) in integer arithmetic (an arithmetic
	// right shift, which C++20 guarantees); the two loops then make it exact
	// whatever the estimate's error.
	const int floorLog2 = std::bit_width(mantissa) - 1 + binaryExponent;
	int decimalExponent = (floorLog2 * 78913) >> 18;
	if (decimalExponent >= 0)
	{
		unit.multiplyByPowerOfTen(decimalExponent);
	}
	else
	{
		remainder.multiplyByPowerOfTen(-decimalExponent);
		gapBelow.multiplyByPowerOfTen(-decimalExponent);
		gapAbove.multiplyByPowerOfTen(-decimalExponent);
	}
	while (remainder < unit)
	{
		remainder.multiplyBySmall(10);
		gapBelow.multiplyBySmall(10);
		gapAbove.multiplyBySmall(10);
		--decimalExponent;
	}
	for (;;)
	{
		detail::BigUnsigned tenUnits = unit;
		tenUnits.multiplyBySmall(10);
		if (remainder < tenUnits) { break; }
		unit = tenUnits;
		++decimalExponent;
	}

	// Seventeen significant digits always identify a double.
	constexpr int MaximumDigitCount = 17;
	std::uint64_t digits = 0;
	for (int digitCount = 1; digitCount <= MaximumDigitCount; ++digitCount)
	{
		std::uint64_t digit = 0;
		while (remainder >= unit)
		{
			remainder.subtract(unit);
			++digit;
		}
		digits = digits * 10 + digit;

		// The floor candidate is `remainder` below the value. The ceiling
		// candidate is `unit - remainder` above it, which is within `gapAbove`
		// exactly when `unit` is within `remainder + gapAbove`.
		detail::BigUnsigned reach = remainder;
		reach.add(gapAbove);
		const bool floorIsInside = boundsAreInside ? remainder <= gapBelow : remainder < gapBelow;
		const bool ceilingIsInside = boundsAreInside ? unit <= reach : unit < reach;

		if (floorIsInside || ceilingIsInside)
		{
			bool takeCeiling = ceilingIsInside;
			if (floorIsInside && ceilingIsInside)
			{
				// Both would read back: take the closer, and the even digit on a tie.
				detail::BigUnsigned twiceRemainder = remainder;
				twiceRemainder.add(remainder);
				const std::strong_ordering order = twiceRemainder <=> unit;
				takeCeiling = order > 0 || (order == 0 && digits % 2 == 1);
			}
			if (takeCeiling) { ++digits; }

			// The ceiling can carry (9.99... to 10), leaving trailing zeros.
			int exponent = decimalExponent - (digitCount - 1);
			while (digits % 10 == 0)
			{
				digits /= 10;
				++exponent;
			}
			return ShortestDecimal{digits, exponent};
		}

		remainder.multiplyBySmall(10);
		gapBelow.multiplyBySmall(10);
		gapAbove.multiplyBySmall(10);
	}

	throw std::logic_error("number_text: no decimal of seventeen digits identifies the value.");
}

// `value` as text in logmu's layout. `value` must be finite.
inline std::string formatNumber(double value, bool useTrueMinus = true)
{
	if (!std::isfinite(value))
	{
		throw std::invalid_argument("number_text: the value must be finite.");
	}
	// U+2212 MINUS SIGN as UTF-8, or U+002D HYPHEN-MINUS.
	const std::string minus = useTrueMinus ? "\xE2\x88\x92" : "-";

	if (value == 0.0) { return std::signbit(value) ? minus + "0" : std::string("0"); }

	const ShortestDecimal decimal = shortestDecimal(std::fabs(value));
	const std::string digits = std::to_string(decimal.digits);
	const int digitCount = static_cast<int>(digits.size());
	const int scientificExponent = decimal.exponent + digitCount - 1;

	constexpr int LowestPlainExponent = -6;
	constexpr int HighestPlainExponent = 14;

	std::string text = std::signbit(value) ? minus : std::string();
	if (scientificExponent >= LowestPlainExponent && scientificExponent <= HighestPlainExponent)
	{
		if (decimal.exponent >= 0)
		{
			text += digits;
			text.append(static_cast<std::size_t>(decimal.exponent), '0');
		}
		else if (scientificExponent >= 0)
		{
			const std::size_t wholeDigitCount = static_cast<std::size_t>(scientificExponent) + 1;
			text += digits.substr(0, wholeDigitCount);
			text += '.';
			text += digits.substr(wholeDigitCount);
		}
		else
		{
			text += "0.";
			text.append(static_cast<std::size_t>(-scientificExponent - 1), '0');
			text += digits;
		}
	}
	else
	{
		text += digits.front();
		if (digitCount > 1)
		{
			text += '.';
			text += digits.substr(1);
		}
		text += 'e';
		if (scientificExponent < 0) { text += minus; }
		text += std::to_string(std::abs(scientificExponent));
	}
	return text;
}

}  // namespace number_text
