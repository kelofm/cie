#pragma once

#ifdef CIE_ENABLE_HDF5

    // --- FEM Includes ---
    #include "packages/numeric/inc/CellBase.hpp"
    #include "packages/numeric/inc/MeshBase.hpp"
    #include "packages/graph/inc/Assembler.hpp"

    // --- STL Includes ---
    #include <filesystem>  // std::filesystem::path
    #include <memory>      // std::unique_ptr
    #include <string>      // std::string
    #include <string_view> // std::string_view
    #include <vector>      // std::vector

namespace cie::io {

struct VTKHDF {
    class Input {
    public:
        Input();

        Input(Ref<const std::filesystem::path> rPath);

        ~Input();

        /// @name Generic Interface
        /// @{

        using Prefix = std::filesystem::path;

        [[nodiscard]] std::vector<std::size_t>
        attributeShape(Ref<const Prefix> rPrefix) const;

        [[nodiscard]] std::size_t
        attributeSize(Ref<const Prefix> rPrefix) const;

        template <class T>
        void readAttribute(Ref<const Prefix> rPrefix,
                           std::span<T> target) const;

        void readAttribute(Ref<const Prefix> rPrefix,
                           Ref<std::string> rTarget) const;

        void readAttribute(Ref<const Prefix> rPrefix,
                           std::string_view target) const;

        [[nodiscard]] std::vector<std::size_t>
        datasetShape(Ref<const Prefix> rPrefix) const;

        [[nodiscard]] std::size_t datasetSize(Ref<const Prefix> rPrefix) const;

        template <class T>
        void readDataset(Ref<const Prefix> rPrefix, std::span<T> target) const;

        /// @}

    private:
        struct Impl;
        std::unique_ptr<Impl> _pImpl;
    }; // class Input

    class Output {
    public:
        enum class AttributeType { Mesh, Cell, Vertex }; // AttributeType

        Output();

        Output(Ref<const std::filesystem::path> rPath);

        ~Output();

        /// @brief Write a mesh of cells to an unstructured grid.
        template <fem::CellLike TCell>
        void writeCells(std::string_view groupName,
                        std::span<const TCell> cells);

        template <class TValue, unsigned Dimension>
        void writePointCloud(std::string_view groupName,
                             std::span<const TValue> coordinates,
                             std::optional<std::array<std::size_t, Dimension>>
                                 maybeGridResolution = {});

        template <class TValue, unsigned Dimension>
        void writeSTL(std::string_view groupName,
                      std::span<const TValue> triangles);

        template <class TValue, unsigned Dimension>
        void writeSegments(std::string_view groupName,
                           std::span<const TValue> segments);

        template <class TValue,
                  fem::DiscretizationLike TMesh,
                  fem::CellLike TCell>
            requires std::is_same_v<typename TCell::Value, TValue>
        void writeFieldVariables(
            std::string_view groupName,
            Ref<const TMesh> rMesh,
            std::span<const TCell> cells,
            Ref<const fem::Assembler> rAssembler,
            std::vector<std::pair<std::string, std::span<const TValue>>>
                fieldVariables);

        template <class TValue>
        void writeFieldVariables(
            std::string_view groupName,
            Ref<const std::vector<std::tuple<std::string,
                                             std::vector<std::size_t>,
                                             std::span<const TValue>>>>
                fieldVariables);

        template <class TValue>
        void writeCellVariables(
            std::string_view groupName,
            std::vector<std::tuple<std::string,
                                   std::vector<std::size_t>,
                                   std::span<const TValue>>> cellVariables);

    protected:
        /// @name Generic Interface
        /// @{

        using Prefix = std::filesystem::path;

        void makeGroup(Ref<const Prefix> rPrefix);

        void link(Ref<const Prefix> rSource, Ref<const Prefix> rTarget);

        void writeAttribute(Ref<const Prefix> rPrefix,
                            Ref<const std::string> rName,
                            std::string_view value);

        template <class T>
        void writeAttribute(Ref<const Prefix> rPrefix,
                            Ref<const std::string> rName,
                            std::span<const T> value);

        template <class TValue, unsigned Dimension>
        void writeDataset(Ref<const Prefix> rPrefix,
                          std::array<const std::size_t, Dimension> shape,
                          std::span<const TValue> data);

        /// @}

    private:
        struct Impl;
        std::unique_ptr<Impl> _pImpl;
    }; // class Output
}; // struct VTKHDF

} // namespace cie::io

    #include "packages/io/impl/VTKHDF_impl.hpp"

#endif
