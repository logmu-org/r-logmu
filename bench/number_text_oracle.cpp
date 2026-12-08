// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

// DEVELOPMENT-ONLY check of src/number_text/NumberText.hpp. Not part of the
// package: `bench/` is excluded from the build.
//
// It makes three checks on every value:
//  1. `number_text::shortestDecimal()` gives the same digits as the standard
//     library's shortest `std::to_chars`;
//  2. the formatted string, read by `exactRead()` below, is the same double;
//  3. the formatted string, read by `std::from_chars`, is the same double.
//
// `exactRead()` is the reference. IEEE 754-2019, section 5.12, requires a
// decimal string to convert to the nearest double, a tie going to the even
// mantissa, and `exactRead()` does precisely that in whole-number arithmetic,
// so check 2 does not rest on any library's reader being right. Checks 1 and 3
// need a standard library whose `<charconv>` supports `double` (GCC 11 or
// later), which is why the package itself cannot rely on those functions.
//
// No check uses `std::strtod` as a reader. The mingw-w64 one in Rtools45 is not
// correctly rounded: on 2026-11-19 it read 66 of the first 529,102 strings
// back as the next double up, every one a value just below a power of two,
// where Python's reader and `std::from_chars` both recover the original.
// `std::strtod` is used below only to manufacture test values.
//
// Build and run from the repository root with the Rtools compiler:
//
//   g++ -std=c++20 -O2 -Wall -Wextra -Wstrict-aliasing=2 -Isrc bench/number_text_oracle.cpp -o number_text_oracle.exe
//   ./number_text_oracle.exe [random count, default 3000000]

#include <algorithm>
#include <bit>
#include <charconv>
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <random>
#include <string>

#include "number_text/NumberText.hpp"

namespace
{

long long checkedCount = 0;
long long failureCount = 0;
long long digitFailureCount = 0;
long long exactReadFailureCount = 0;
long long libraryReadFailureCount = 0;

// `text` as the nearest double, a tie going to the even mantissa, found with
// exact whole-number arithmetic. `text` must be in the layout `formatNumber()`
// writes with the ASCII minus, and its value must be within the range of a
// double; anything else gives NaN.
//
// The text is `decimalDigits * 10^decimalExponent`, held as the exact fraction
// `numerator / denominator`. A binary exponent is chosen so that the fraction,
// divided by 2^binaryExponent, lies in [2^52, 2^53), or below 2^52 for a
// subnormal. Long division then yields the whole part, which is the mantissa
// rounded down, and the remainder decides the rounding.
double exactRead(const std::string& text)
{
	using number_text::detail::BigUnsigned;
	const double notANumber = std::numeric_limits<double>::quiet_NaN();

	std::size_t position = 0;
	const bool isNegative = !text.empty() && text[0] == '-';
	if (isNegative) { ++position; }

	std::uint64_t decimalDigits = 0;
	int digitCount = 0;
	int decimalExponent = 0;
	bool afterDecimalMark = false;
	for (; position < text.size() && text[position] != 'e'; ++position)
	{
		const char character = text[position];
		if (character == '.' && !afterDecimalMark)
		{
			afterDecimalMark = true;
			continue;
		}
		if (character < '0' || character > '9' || digitCount == 19) { return notANumber; }
		decimalDigits = decimalDigits * 10 + static_cast<std::uint64_t>(character - '0');
		if (decimalDigits != 0) { ++digitCount; }
		if (afterDecimalMark) { --decimalExponent; }
	}
	if (position < text.size())
	{
		++position;
		const bool exponentIsNegative = position < text.size() && text[position] == '-';
		if (exponentIsNegative) { ++position; }
		if (position == text.size()) { return notANumber; }
		int writtenExponent = 0;
		for (; position < text.size(); ++position)
		{
			const char character = text[position];
			if (character < '0' || character > '9' || writtenExponent > 999) { return notANumber; }
			writtenExponent = writtenExponent * 10 + (character - '0');
		}
		decimalExponent += exponentIsNegative ? -writtenExponent : writtenExponent;
	}
	if (decimalDigits == 0) { return isNegative ? -0.0 : 0.0; }
	if (decimalExponent > 308 || decimalExponent < -360) { return notANumber; }

	BigUnsigned numerator(decimalDigits);
	BigUnsigned denominator(1);
	if (decimalExponent >= 0)
	{
		numerator.multiplyByPowerOfTen(decimalExponent);
	}
	else
	{
		denominator.multiplyByPowerOfTen(-decimalExponent);
	}

	// An estimate of the binary exponent, which the two loops then make exact.
	constexpr int LowestBinaryExponent = -1074;
	constexpr double Log2Of10 = 3.321928094887362;
	const double estimate = std::log2(static_cast<double>(decimalDigits)) + decimalExponent * Log2Of10;
	int binaryExponent = std::max(static_cast<int>(std::floor(estimate)) - 52, LowestBinaryExponent);
	if (binaryExponent >= 0)
	{
		denominator.shiftLeft(binaryExponent);
	}
	else
	{
		numerator.shiftLeft(-binaryExponent);
	}
	BigUnsigned topOfRange = denominator;
	topOfRange.shiftLeft(53);
	while (numerator >= topOfRange)
	{
		denominator.multiplyBySmall(2);
		topOfRange.multiplyBySmall(2);
		++binaryExponent;
	}
	BigUnsigned leadingBitValue = denominator;
	leadingBitValue.shiftLeft(52);
	while (numerator < leadingBitValue && binaryExponent > LowestBinaryExponent)
	{
		numerator.multiplyBySmall(2);
		--binaryExponent;
	}

	// Long division, one bit at a time from the top. Doubling the remainder
	// stands in for halving the divisor.
	std::uint64_t mantissa = 0;
	BigUnsigned remainder = numerator;
	for (int bit = 52; bit >= 0; --bit)
	{
		mantissa *= 2;
		if (remainder >= leadingBitValue)
		{
			remainder.subtract(leadingBitValue);
			++mantissa;
		}
		if (bit > 0) { remainder.multiplyBySmall(2); }
	}

	// Round to nearest, a tie going to the even mantissa.
	BigUnsigned twiceRemainder = remainder;
	twiceRemainder.add(remainder);
	const std::strong_ordering order = twiceRemainder <=> leadingBitValue;
	if (order > 0 || (order == 0 && mantissa % 2 == 1)) { ++mantissa; }

	// A mantissa of 2^53 is still exact as a double, and `ldexp` is exact for
	// every result in range, subnormals included.
	const double magnitude = std::ldexp(static_cast<double>(mantissa), binaryExponent);
	return isNegative ? -magnitude : magnitude;
}

number_text::ShortestDecimal standardShortest(double value)
{
	char buffer[64];
	const std::to_chars_result result = std::to_chars(buffer, buffer + sizeof buffer, value, std::chars_format::scientific);
	const std::string text(buffer, result.ptr);

	const std::size_t exponentMark = text.find('e');
	std::uint64_t digits = 0;
	int digitCount = 0;
	for (std::size_t index = 0; index < exponentMark; ++index)
	{
		if (text[index] == '.') { continue; }
		digits = digits * 10 + static_cast<std::uint64_t>(text[index] - '0');
		++digitCount;
	}
	int exponent = std::atoi(text.c_str() + exponentMark + 1) - (digitCount - 1);
	while (digits % 10 == 0)
	{
		digits /= 10;
		++exponent;
	}
	return number_text::ShortestDecimal{digits, exponent};
}

double readText(const std::string& text)
{
	double value = std::numeric_limits<double>::quiet_NaN();
	const std::from_chars_result result = std::from_chars(text.data(), text.data() + text.size(), value);
	const bool readEverything = result.ec == std::errc() && result.ptr == text.data() + text.size();
	return readEverything ? value : std::numeric_limits<double>::quiet_NaN();
}

void check(double value)
{
	if (!std::isfinite(value) || value == 0.0) { return; }
	value = std::fabs(value);
	++checkedCount;

	const number_text::ShortestDecimal ours = number_text::shortestDecimal(value);
	const number_text::ShortestDecimal standard = standardShortest(value);
	const std::string text = number_text::formatNumber(value, false);
	const double readBack = readText(text);
	const std::string negativeText = number_text::formatNumber(-value, false);
	const double negativeReadBack = readText(negativeText);

	const double exactReadBack = exactRead(text);
	const double negativeExactReadBack = exactRead(negativeText);

	const auto sameDouble = [](double left, double right)
	{
		return std::bit_cast<std::uint64_t>(left) == std::bit_cast<std::uint64_t>(right);
	};
	const bool digitsAgree = ours.digits == standard.digits && ours.exponent == standard.exponent;
	const bool exactReadsBack = sameDouble(exactReadBack, value) && sameDouble(negativeExactReadBack, -value);
	const bool libraryReadsBack = sameDouble(readBack, value) && sameDouble(negativeReadBack, -value);
	if (digitsAgree && exactReadsBack && libraryReadsBack) { return; }

	++failureCount;
	if (!digitsAgree) { ++digitFailureCount; }
	if (!exactReadsBack) { ++exactReadFailureCount; }
	if (!libraryReadsBack) { ++libraryReadFailureCount; }
	if (failureCount <= 20)
	{
		std::printf(
			"FAIL %a: ours %llue%d, standard %llue%d, text %s, exact read %a, library read %a\n",
			value,
			static_cast<unsigned long long>(ours.digits),
			ours.exponent,
			static_cast<unsigned long long>(standard.digits),
			standard.exponent,
			text.c_str(),
			exactReadBack,
			readBack);
	}
}

void checkWithNeighbours(double value)
{
	const double infinity = std::numeric_limits<double>::infinity();
	double below = value;
	double above = value;
	check(value);
	for (int step = 0; step < 3; ++step)
	{
		below = std::nextafter(below, 0.0);
		above = std::nextafter(above, infinity);
		check(below);
		check(above);
	}
}

}  // namespace

int main(int argumentCount, char** arguments)
{
	const long long randomCount = argumentCount > 1 ? std::atoll(arguments[1]) : 3'000'000;

	// Every power of two, including the subnormal ones, and the doubles round it.
	for (int exponent = -1074; exponent <= 1023; ++exponent) { checkWithNeighbours(std::ldexp(1.0, exponent)); }

	// Every power of ten as the C library reads it, and the doubles round it.
	for (int exponent = -323; exponent <= 308; ++exponent)
	{
		const std::string text = "1e" + std::to_string(exponent);
		checkWithNeighbours(std::strtod(text.c_str(), nullptr));
	}

	// The limits.
	checkWithNeighbours(std::numeric_limits<double>::denorm_min());
	checkWithNeighbours(std::numeric_limits<double>::min());
	checkWithNeighbours(std::nextafter(std::numeric_limits<double>::max(), 0.0));
	check(std::numeric_limits<double>::max());

	// Whole numbers, and the limits of plain notation.
	for (int whole = 1; whole <= 200'000; ++whole) { check(static_cast<double>(whole)); }
	checkWithNeighbours(9007199254740992.0);
	checkWithNeighbours(1e15);
	checkWithNeighbours(1e-6);

	// A tie between two seventeen-digit candidates: the true value ends ...624.25.
	checkWithNeighbours(1125899906842624.25);
	for (int step = 0; step < 100'000; ++step) { check(1125899906842624.0 + 0.25 * step); }

	std::mt19937_64 generator(20261119);

	// Short decimals such as a user would type.
	std::uniform_int_distribution<std::uint64_t> mantissaChoice(1, 999'999'999);
	std::uniform_int_distribution<int> scaleChoice(-30, 30);
	for (long long index = 0; index < randomCount; ++index)
	{
		const std::string text = std::to_string(mantissaChoice(generator)) + "e" + std::to_string(scaleChoice(generator));
		check(std::strtod(text.c_str(), nullptr));
	}

	// Uniformly random bit patterns, which cover every binary exponent.
	for (long long index = 0; index < randomCount; ++index)
	{
		check(std::bit_cast<double>(generator()));
	}

	// Random subnormals.
	for (long long index = 0; index < randomCount / 10; ++index)
	{
		check(std::bit_cast<double>(generator() >> 12));
	}

	std::printf(
		"checked %lld values, %lld failures (digits %lld, exact read %lld, library read %lld)\n",
		checkedCount,
		failureCount,
		digitFailureCount,
		exactReadFailureCount,
		libraryReadFailureCount);
	return failureCount == 0 ? 0 : 1;
}
