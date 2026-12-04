#pragma once

// --- External Includes ---
#include "nlohmann/json_fwd.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/RuntimeConst.hpp"
#include "packages/compile_time/packages/concepts/inc/container_concepts.hpp"
#include "packages/compile_time/packages/parameter_pack/inc/Match.hpp"
#include "packages/macros/inc/checks.hpp"
#include "packages/types/inc/modifiers.hpp"
#include "packages/stl_extension/inc/StaticArray.hpp"

// --- STL Includes ---
#include <istream>
#include <ostream>
#include <filesystem>
#include <span>

namespace cie::io {
class JSONObject;
} // namespace cie::io

namespace cie::concepts::io {

template <class T>
concept SupportedBase =
    ct::Match<std::decay_t<T>>::template Any<bool,
                                             int,
                                             long int,
                                             long long,
                                             Size,
                                             float,
                                             double,
                                             std::string,
                                             cie::io::JSONObject,
                                             std::nullptr_t>;

template <class T>
concept SupportedType =
    SupportedBase<T> || (Container<std::decay_t<T>> &&
                         SupportedBase<typename std::decay_t<T>::value_type>);
} // namespace cie::concepts::io

namespace cie::io {

/** @brief Basic interface for a json parser
 *  @details supported types for io:
 *           - bool
 *           - int
 *           - cie::Size
 *           - float
 *           - double
 *           - std::string
 *           - JSONObject
 *           - nullptr
 *           - std::vector of any above except bool
 *           - StaticArray of any above with size 1, 2, or 3
 *  @ingroup cieutils
 */
class JSONObject {
public:
    using content_type = nlohmann::json;

private:
    template <class Value> class IteratorBase {
    public:
        using value_type = typename CopyConstQualifier<Value, JSONObject>::Type;
        using pointer = value_type*;
        using reference = value_type&;
        using difference_type = int;

    public:
        IteratorBase(value_type& rJSON);

        IteratorBase(value_type& rJSON, difference_type index);

        IteratorBase() = delete;

        IteratorBase(IteratorBase&& rRhs) = default;

        IteratorBase(const IteratorBase& rRhs)
            requires concepts::Const<Value>
        = default;

        IteratorBase& operator=(IteratorBase&& rRhs) = default;

        IteratorBase& operator=(const IteratorBase& rRhs)
            requires concepts::Const<Value>
        = default;

        value_type operator*();

        const value_type operator*() const;

        IteratorBase& operator++();

        IteratorBase operator++(int);

        IteratorBase& operator--();

        IteratorBase operator--(int);

        bool operator!=(const IteratorBase& rRhs) const;

        bool operator<(const IteratorBase& rRhs) const;

        bool operator<=(const IteratorBase& rRhs) const;

        bool operator>(const IteratorBase& rRhs) const;

        bool operator>=(const IteratorBase& rRhs) const;

        std::string key() const;

        value_type value();

        value_type value() const;

    private:
        value_type* get();

        const value_type* get() const;

        value_type* _p_base;

        difference_type _index;
    }; // class IteratorBase

public:
    using iterator = IteratorBase<JSONObject>;
    using const_iterator = IteratorBase<const JSONObject>;

public:
    JSONObject();

    JSONObject(const JSONObject& rRhs);

    JSONObject(JSONObject&& rRhs) noexcept;

    JSONObject& operator=(JSONObject&& rRhs) noexcept;

    JSONObject& operator=(const JSONObject& rRhs);

    JSONObject(const std::string& rJSONString);

    explicit JSONObject(std::string&& rJSONString);

    explicit JSONObject(const std::filesystem::path& rFilePath);

    JSONObject(std::istream& rStream);

    /// Constructor for operator[]
    JSONObject(content_type* pContents);

    /// Constructor for operator[] const
    JSONObject(const content_type* pContents);

    ~JSONObject();

    /// Get the value associated to the specified key
    [[nodiscard]] JSONObject operator[](const std::string& rKey);

    /// Get the value associated to the specified key
    [[nodiscard]] const JSONObject operator[](const std::string& rKey) const;

    /// Get the specified component if this is an array
    [[nodiscard]] JSONObject operator[](Size index);

    /// Get the specified component if this is an array
    [[nodiscard]] const JSONObject operator[](Size index) const;

    template <concepts::io::SupportedType TValue>
    void push_back(TValue&& rValue);

    /** Create a new string item with the specified key and value
     *  @details implicitly converts char arrays to std::string
     */
    JSONObject& add(const std::string& rKey,
                    const std::string& rValue,
                    bool allowOverwrite = false);

    /// Create a new item with the specified key and value
    template <concepts::io::SupportedType TValue>
    JSONObject& add(const std::string& rKey,
                    const TValue& rValue,
                    bool allowOverwrite = false);

    /** Set the json value to the specified string
     *  @details implicitly converts char arrays to std::string
     */
    JSONObject& set(const std::string& rValue);

    /// Set the json value to the specified one
    template <concepts::io::SupportedType TValue>
    JSONObject& set(const TValue& rValue);

    /// Parse this as an instance of the template parameter
    template <concepts::io::SupportedType TValue> TValue as() const;

    /// Return true if this can be converted to an instance of the template parameter
    template <concepts::io::SupportedType TValue> bool is() const;

    /// Check if this is a json array
    [[nodiscard]] bool isArray() const;

    /// Check if this is a json object
    [[nodiscard]] bool isObject() const;

    /// Return true if this has an item with a matching key
    [[nodiscard]] bool hasKey(const std::string& rKey) const;

    /// Item size
    [[nodiscard]] Size size() const;

    [[nodiscard]] iterator begin();

    [[nodiscard]] const_iterator begin() const;

    [[nodiscard]] iterator end();

    [[nodiscard]] const_iterator end() const;

    /// Get wrapped object
    [[nodiscard]] const content_type& contents() const;

    /// Get wrapped object
    [[nodiscard]] content_type& contents();

    void prettyPrint(Ref<std::ostream> rStream, int indentation = 4) const;

private:
    /// Set / get helper class
    template <class TValue> struct SetGet {
        static void set(JSONObject& rJSON, const TValue& rValue);

        static TValue as(const JSONObject& rJSON);
    };

    /// Type identification and initialization helper
    template <class TValue> struct TypeQuery {
        static bool is(const JSONObject& rJSON);

        static JSONObject addDefault(JSONObject& rJSON,
                                     const std::string& rKey);
    };

    /// Type-safe initialization of a new item's value
    template <concepts::io::SupportedType TValue>
    JSONObject addDefault(const std::string& rKey);

protected:
    utils::RuntimeConst<content_type> _pContents;

private:
    bool _isRoot;
}; // class JSONObject

/// @ingroup cieutils
class JSONSchemaLoader {
public:
    JSONSchemaLoader();

    explicit JSONSchemaLoader(Ref<const std::filesystem::path> rLibraryRoot);

    explicit JSONSchemaLoader(
        std::span<const std::filesystem::path> libraryRoots);

    ~JSONSchemaLoader();

    void addLibraryRoot(Ref<const std::filesystem::path> rLibraryRoot);

    JSONObject load(Ref<const std::string> rURI) const;

private:
    std::vector<std::filesystem::path> _roots;
}; // class JSONSchemaLoader

/// @ingroup cieutils
class JSONSchema {
public:
    JSONSchema();

    JSONSchema(Ref<const JSONObject> rSchema,
               Ref<const JSONSchemaLoader> rLoader = {});

    JSONSchema(RightRef<JSONObject> rSchema,
               RightRef<JSONSchemaLoader> rLoader);

    JSONSchema(JSONSchema&&) noexcept;

    ~JSONSchema();

    JSONSchema& operator=(JSONSchema&& rRHS) noexcept;

    void resolve();

    void validate(Ref<const JSONObject> rJSON) const;

    /// @brief Check whether @p rJSON satisfies this schema without throwing.
    [[nodiscard]] bool isValid(Ref<const JSONObject> rJSON) const noexcept;

    void validateAndFillDefaults(Ref<JSONObject> rJSON) const;

    /// @ingroup cieutils
    friend std::ostream& operator<<(Ref<std::ostream> rStream,
                                    Ref<const JSONSchema> rSchema);

private:
    JSONSchema(const JSONSchema&) = delete;

    JSONSchema& operator=(const JSONSchema&) = delete;

    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class JSONSchema

/// @ingroup cieutils
std::ostream& operator<<(std::ostream& rStream, const JSONObject& rJSON);

} // namespace cie::io

#include "packages/io/impl/json_impl.hpp"
