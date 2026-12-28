// LogMu mortality experience analysis and model fitting
//
// This file is licensed to you under the Apache Licence 2.0.
//
// Copyright (c) Tim Gordon

#pragma once

#include <optional>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>
#include "veil/CategoryDomain.hpp"
#include "veil/Node.hpp"
#include "veil/Op.hpp"
#include "veil/Tree.hpp"
#include "veil/Type.hpp"
#include "veil/TypeFull.hpp"

namespace veil
{

// Turns the strings a front end wrote into the codes the core compares.
//
// A text literal crosses as a string and reaches here still one: `.i$sex == "male"` is a category
// column against text until this pass resolves "male" against the column's domain. After it, no
// Type::Text remains anywhere in the tree, which is the postcondition the lowering guard leans on.
//
// THE LITERAL IS RESOLVED AGAINST THE DOMAIN OF WHAT IT IS COMPARED WITH. A categorical's labels, or a
// naxp's pattern through the front end's encoder. Reading the annotated types is what finds a literal
// wherever a category value is expected, rather than only beside a column.
//
// TEXT THAT NAMES NO CATEGORY IS AN ERROR (ruled 2026-11-18). A declared domain is a closed list, so
// `.i$sex == "mlae"` can only be a typo, and the domain does not depend on the data -- so a level
// missing from one dataset of a batch is still a category. For a naxp it matters more still: text the
// pattern rejects would encode to 0 and quietly match every invalid postcode.
//
// RUNS DIRECTLY AFTER passAnnotateTypes, which is what makes the operand types available, and before
// passInsertCoercions, which has nothing to say about a category.

namespace detail
{

inline bool isTextLiteral(const Node& node) noexcept
{
    return isLit(node) && node.type.has_value() && node.type->type == Type::Text
        && std::holds_alternative<std::string>(std::get<LitPayload>(node.payload).value);
}

inline bool isCategory(const Node& node) noexcept
{
    return node.type.has_value() && node.type->type == Type::Category;
}

} // namespace detail

inline void passEncodeText(Tree& tree, const DomainTable& domains)
{
    for (NodeId id = 0; id < static_cast<NodeId>(tree.size()); ++id)
    {
        // Re-read rather than held: the loop rewrites nodes, and a reference taken before a rewrite
        // would be describing the payload the node no longer has.
        if (!isCall(tree.at(id))) { continue; }

        const CallPayload call = std::get<CallPayload>(tree.at(id).payload);
        if (!isComparisonOp(call.op) || call.args.size() != 2) { continue; }

        // Which side is the string and which the category. An ordering reaches here only where the
        // category's domain is ordered, which passAnnotateTypes has already checked.
        const NodeId first = call.args[0];
        const NodeId second = call.args[1];

        NodeId literalId = invalidNodeId;
        NodeId categoryId = invalidNodeId;
        if (detail::isTextLiteral(tree.at(first)) && detail::isCategory(tree.at(second)))
        {
            literalId = first;
            categoryId = second;
        }
        else if (detail::isTextLiteral(tree.at(second)) && detail::isCategory(tree.at(first)))
        {
            literalId = second;
            categoryId = first;
        }
        else
        {
            continue;
        }

        const TypeFull codeType = *tree.at(categoryId).type;
        const std::string text = std::get<std::string>(std::get<LitPayload>(tree.at(literalId).payload).value);
        const std::optional<int32_t> code = domains.codeOf(codeType.domain, text);

        if (!code.has_value())
        {
            throw std::runtime_error("veil: \"" + text + "\" is not a category of the domain it is "
                                     "compared with (" + domains.describe(codeType.domain) + ").");
        }

        // Encoded on the literal itself, so a literal reached by two comparisons is resolved once and
        // read twice: the second visit finds a category rather than text and passes over it. `%in%`
        // desugars to one comparison per element, so more than one use is the ordinary shape here.
        //
        // `emplace` rather than assignment on both: TypeFull holds its members const, which makes it
        // constructible but not assignable.
        tree.at(literalId).payload.emplace<LitPayload>(LitPayload{LiteralValue(static_cast<int>(*code)), codeType});
        tree.at(literalId).type.emplace(codeType);
    }

    // NOTHING MAY STILL BE TEXT. A text literal that met no category value, or a column of strings
    // that was never encoded, would otherwise reach lowering and be refused there on storage -- a
    // complaint about how veil holds a value, to a user who asked a question about strings.
    for (NodeId id = 0; id < static_cast<NodeId>(tree.size()); ++id)
    {
        const Node& node = tree.at(id);
        if (!node.type.has_value() || node.type->type != Type::Text) { continue; }

        if (isField(node))
        {
            throw std::runtime_error(
                "veil: column `" + std::get<FieldPayload>(node.payload).name + "` holds text that has "
                "not been encoded; encode it with `encode()` and a `category_domain` or naxp domain.");
        }
        throw std::runtime_error(
            "veil: a text value can only be compared with a category value.");
    }
}

} // namespace veil
