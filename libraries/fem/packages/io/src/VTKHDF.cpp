#ifdef CIE_ENABLE_HDF5

    // --- External Includes ---
    #include "H5Cpp.h"
    #include <H5Opublic.h>
    #include <H5Ppublic.h>
    #include <H5DcreatProp.h>

    // --- FEM Includes ---
    #include "packages/io/inc/VTKHDF.hpp"

    // --- Utility Includes ---
    #include "packages/macros/inc/exceptions.hpp"
    #include "packages/maths/inc/OuterProduct.hpp"

    // --- STL Includes ---
    #include <array>   // std::array
    #include <numeric> // std::accumulate
    #include <variant> // std::variant
    #include <sstream> // std::stringstream

namespace cie::io {

    #define CIE_CHECK_FOR_HDF5_ERROR(FUNCTION_NAME, RETURN_VALUE)              \
        if (RETURN_VALUE < 0) {                                                \
            std::stringstream message;                                         \
            message << "call to " << FUNCTION_NAME << " returned error code "  \
                    << RETURN_VALUE << " with message:\n";                     \
            const auto callback = [](unsigned depth,                           \
                                     const H5E_error_t* pErrorDescriptor,      \
                                     void* pStream) -> herr_t {                \
                Ref<std::stringstream> rStream =                               \
                    *static_cast<Ptr<std::stringstream>>(pStream);             \
                if (!depth)                                                    \
                    rStream << pErrorDescriptor->desc << "\n";                 \
                rStream << "in file " << pErrorDescriptor->file_name << ":"    \
                        << pErrorDescriptor->line << " in function "           \
                        << pErrorDescriptor->func_name << "\n";                \
                return 0;                                                      \
            };                                                                 \
            H5Ewalk(H5E_DEFAULT,                                               \
                    H5E_WALK_UPWARD,                                           \
                    callback,                                                  \
                    static_cast<Ptr<void>>(&message));                         \
            CIE_THROW(Exception, message.str());                               \
        }

template <class T>
concept H5EntityLike =
    std::is_same_v<T, H5::Group> || std::is_same_v<T, H5::DataSet>;

H5::Group findGroup(Ref<const std::filesystem::path> rPrefix,
                    Ref<const H5::H5File> rFile) {
    CIE_BEGIN_EXCEPTION_TRACING
        H5::Group group = rFile.openGroup("/");
        std::string groupName;

        for (const auto& rGroupName : rPrefix) {
            const auto& rString = rGroupName.string();
            groupName.resize(rString.size());
            std::copy(rString.begin(), rString.end(), groupName.begin());
            group = group.openGroup(groupName.c_str());
        } // for rGroupName in rPrefix

        return group;
    CIE_END_EXCEPTION_TRACING
}

H5::DataSet findDataset(Ref<const std::filesystem::path> rPrefix,
                        Ref<const H5::H5File> rFile) {
    CIE_BEGIN_EXCEPTION_TRACING
        H5::Group parent = findGroup(rPrefix.parent_path(), rFile);
        const auto& rDatasetName = rPrefix.filename().string();
        std::string datasetString;
        datasetString.resize(rDatasetName.size());
        std::copy(
            rDatasetName.begin(), rDatasetName.end(), datasetString.begin());
        return parent.openDataSet(datasetString.c_str());
    CIE_END_EXCEPTION_TRACING
}

std::variant<H5::Group, H5::DataSet>
find(Ref<const std::filesystem::path> rPrefix, Ref<const H5::H5File> rFile) {
    CIE_BEGIN_EXCEPTION_TRACING
        H5::Group parent = findGroup(rPrefix.parent_path(), rFile);
        const auto& rChildName = rPrefix.filename().string();
        std::string childName;
        childName.resize(rChildName.size());
        std::copy(rChildName.begin(), rChildName.end(), childName.begin());

        const auto childType = parent.childObjType(childName.c_str());
        if (childType == H5O_TYPE_GROUP) {
            return parent.openGroup(childName.c_str());
        } else if (childType == H5O_TYPE_DATASET) {
            return parent.openDataSet(childName.c_str());
        } else
            CIE_THROW(Exception, rPrefix << " is of invalid type")
    CIE_END_EXCEPTION_TRACING
}

template <class T> static H5::PredType getH5Type() {
    if constexpr (std::is_same_v<T, int>) {
        if constexpr (sizeof(int) == 4)
            return H5::PredType::NATIVE_INT32;
        else if constexpr (sizeof(int) == 8)
            return H5::PredType::NATIVE_INT64;
        else
            static_assert(std::is_same_v<T, void>, "unsupported type");
    } else if constexpr (std::is_same_v<T, unsigned>) {
        if constexpr (sizeof(unsigned) == 4)
            return H5::PredType::NATIVE_UINT32;
        else if constexpr (sizeof(unsigned) == 8)
            return H5::PredType::NATIVE_UINT64;
        else
            static_assert(std::is_same_v<T, void>, "unsupported type");
    } else if constexpr (std::is_same_v<T, std::size_t>) {
        if constexpr (sizeof(std::size_t) == 4)
            return H5::PredType::NATIVE_UINT32;
        else if constexpr (sizeof(std::size_t) == 8)
            return H5::PredType::NATIVE_UINT64;
        else
            static_assert(std::is_same_v<T, void>, "unsupported type");
    } else if constexpr (std::is_same_v<T, std::int8_t>)
        return H5::PredType::NATIVE_INT8;
    else if constexpr (std::is_same_v<T, std::uint8_t>)
        return H5::PredType::NATIVE_UINT8;
    else if constexpr (std::is_same_v<T, std::int64_t>)
        return H5::PredType::NATIVE_INT64;
    else if constexpr (std::is_same_v<T, float>)
        return H5::PredType::IEEE_F32LE;
    else if constexpr (std::is_same_v<T, double>)
        return H5::PredType::IEEE_F64LE;
    else
        static_assert(std::is_same_v<T, void>, "unsupported_type");
}

struct VTKHDF::Input::Impl {
    using Prefix = VTKHDF::Input::Prefix;

    Impl(Ref<const std::filesystem::path> rPath)
        : file() {
        CIE_BEGIN_EXCEPTION_TRACING
            H5std_string h5Path;
            const auto& rPathString = rPath.string();
            h5Path.resize(rPathString.size());

            std::copy(rPathString.begin(), rPathString.end(), h5Path.begin());

            // Open the input file in read-only mode.
            file = H5::H5File(h5Path, H5F_ACC_RDONLY);
        CIE_END_EXCEPTION_TRACING
    }

    static std::vector<std::size_t> getShape(Ref<const H5::DataSpace> rSpace) {
        CIE_BEGIN_EXCEPTION_TRACING
            const int dimensionCount = rSpace.getSimpleExtentNdims();
            CIE_CHECK(0 <= dimensionCount,
                      std::format("failed to read dataspace rank: {}",
                                  dimensionCount))

            std::vector<hsize_t> h5Shape(dimensionCount);
            if (dimensionCount)
                rSpace.getSimpleExtentDims(h5Shape.data());

            std::vector<std::size_t> shape(h5Shape.size());
            std::copy(h5Shape.begin(), h5Shape.end(), shape.begin());
            return shape;
        CIE_END_EXCEPTION_TRACING
    }

    static std::size_t getSize(Ref<const std::vector<std::size_t>> rShape) {
        return std::accumulate(rShape.begin(),
                               rShape.end(),
                               std::size_t{1},
                               std::multiplies<std::size_t>());
    }

    static H5::Attribute openAttribute(Ref<const Prefix> rPrefix,
                                       Ref<const H5::H5File> rFile) {
        CIE_BEGIN_EXCEPTION_TRACING
            const auto& rAttributeName = rPrefix.filename().string();
            return std::visit(
                [&rAttributeName](auto entity) -> H5::Attribute {
                    return entity.openAttribute(rAttributeName.c_str());
                },
                find(rPrefix.parent_path(), rFile));
        CIE_END_EXCEPTION_TRACING
    }

    std::vector<std::size_t> attributeShape(Ref<const Prefix> rPrefix) const {
        CIE_BEGIN_EXCEPTION_TRACING
            return getShape(openAttribute(rPrefix, file).getSpace());
        CIE_END_EXCEPTION_TRACING
    }

    std::size_t attributeSize(Ref<const Prefix> rPrefix) const {
        CIE_BEGIN_EXCEPTION_TRACING
            return getSize(getShape(openAttribute(rPrefix, file).getSpace()));
        CIE_END_EXCEPTION_TRACING
    }

    std::vector<std::size_t> datasetShape(Ref<const Prefix> rPrefix) const {
        CIE_BEGIN_EXCEPTION_TRACING
            return getShape(findDataset(rPrefix, file).getSpace());
        CIE_END_EXCEPTION_TRACING
    }

    std::size_t datasetSize(Ref<const Prefix> rPrefix) const {
        CIE_BEGIN_EXCEPTION_TRACING
            return getSize(getShape(findDataset(rPrefix, file).getSpace()));
        CIE_END_EXCEPTION_TRACING
    }

    template <class T>
    void readAttribute(Ref<const Prefix> rPrefix, std::span<T> target) const {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::Attribute attribute = openAttribute(rPrefix, file);
            const std::size_t size = getSize(getShape(attribute.getSpace()));
            CIE_CHECK(target.size() == size,
                      std::format("attribute \"{}\" has {} elements, but the "
                                  "target buffer has {}",
                                  rPrefix.string(),
                                  size,
                                  target.size()))
            attribute.read(getH5Type<T>(), target.data());
        CIE_END_EXCEPTION_TRACING
    }

    void readAttribute(Ref<const Prefix> rPrefix,
                       Ref<std::string> rTarget) const {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::Attribute attribute = openAttribute(rPrefix, file);
            H5::DataType type = attribute.getDataType();
            CIE_CHECK(type.getClass() == H5T_STRING,
                      std::format("attribute \"{}\" is not a string",
                                  rPrefix.string()))

            H5std_string value;
            attribute.read(type, value);
            rTarget.assign(value.c_str(), value.size());
        CIE_END_EXCEPTION_TRACING
    }

    void readAttribute(Ref<const Prefix> rPrefix,
                       std::string_view target) const {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::Attribute attribute = openAttribute(rPrefix, file);
            H5::DataType type = attribute.getDataType();
            CIE_CHECK(type.getClass() == H5T_STRING,
                      std::format("attribute \"{}\" is not a string",
                                  rPrefix.string()))

            H5std_string value;
            attribute.read(type, value);
            CIE_CHECK(value.size() <= target.size(),
                      std::format("attribute \"{}\" has {} characters, but the "
                                  "target buffer has {}",
                                  rPrefix.string(),
                                  value.size(),
                                  target.size()))
            std::copy(
                value.begin(), value.end(), const_cast<char*>(target.data()));
        CIE_END_EXCEPTION_TRACING
    }

    template <class T>
    void readDataset(Ref<const Prefix> rPrefix, std::span<T> target) const {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::DataSet dataset = findDataset(rPrefix, file);
            const std::size_t size = getSize(getShape(dataset.getSpace()));
            CIE_CHECK(target.size() == size,
                      std::format("dataset \"{}\" has {} elements, but the "
                                  "target buffer has {}",
                                  rPrefix.string(),
                                  size,
                                  target.size()))
            dataset.read(target.data(), getH5Type<T>());
        CIE_END_EXCEPTION_TRACING
    }

    H5::H5File file;
}; // struct VTKHDF::Input::Impl

VTKHDF::Input::Input()
    : Input("input.vtkhdf") {}

VTKHDF::Input::Input(Ref<const std::filesystem::path> rPath)
    : _pImpl(new Impl(rPath)) {}

VTKHDF::Input::~Input() = default;

std::vector<std::size_t>
VTKHDF::Input::attributeShape(Ref<const Prefix> rPrefix) const {
    return _pImpl->attributeShape(rPrefix);
}

std::size_t VTKHDF::Input::attributeSize(Ref<const Prefix> rPrefix) const {
    return _pImpl->attributeSize(rPrefix);
}

template <class T>
void VTKHDF::Input::readAttribute(Ref<const Prefix> rPrefix,
                                  std::span<T> target) const {
    _pImpl->readAttribute(rPrefix, target);
}

void VTKHDF::Input::readAttribute(Ref<const Prefix> rPrefix,
                                  Ref<std::string> rTarget) const {
    _pImpl->readAttribute(rPrefix, rTarget);
}

void VTKHDF::Input::readAttribute(Ref<const Prefix> rPrefix,
                                  std::string_view target) const {
    _pImpl->readAttribute(rPrefix, target);
}

std::vector<std::size_t>
VTKHDF::Input::datasetShape(Ref<const Prefix> rPrefix) const {
    return _pImpl->datasetShape(rPrefix);
}

std::size_t VTKHDF::Input::datasetSize(Ref<const Prefix> rPrefix) const {
    return _pImpl->datasetSize(rPrefix);
}

template <class T>
void VTKHDF::Input::readDataset(Ref<const Prefix> rPrefix,
                                std::span<T> target) const {
    _pImpl->readDataset(rPrefix, target);
}

struct VTKHDF::Output::Impl {
    using Prefix = VTKHDF::Output::Prefix;

    Impl(Ref<const std::filesystem::path> rPath)
        : file() {
        CIE_BEGIN_EXCEPTION_TRACING
            H5std_string h5Path;
            const auto& rPathString = rPath.string();
            h5Path.resize(rPathString.size());

            std::copy(rPathString.begin(), rPathString.end(), h5Path.begin());

            // Create or wipe the output file.
            file = H5::H5File(h5Path, H5F_ACC_TRUNC);
        CIE_END_EXCEPTION_TRACING

        // Define VTKHDF root with its required attributes.
        CIE_BEGIN_EXCEPTION_TRACING
            H5::Group rootGroup = this->makeGroup("/VTKHDF");
            const std::array<int, 2> version{2, 4};
            this->writeAttribute<H5::Group, int>(rootGroup, "Version", version);
            this->writeAttribute(rootGroup, "Type", "MultiBlockDataSet");
        CIE_END_EXCEPTION_TRACING
    }

    H5::Group makeGroup(Ref<const Prefix> rPrefix) {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::Group group = file.openGroup("/");
            std::string groupName;

            for (Ref<const Prefix> rComponent : rPrefix) {
                const auto& rString = rComponent.string();
                groupName.resize(rString.size());
                std::copy(rString.begin(), rString.end(), groupName.begin());

                if (group.nameExists(groupName.c_str())) {
                    CIE_CHECK(
                        group.childObjType(groupName.c_str()) == H5O_TYPE_GROUP,
                        std::format("cannot create H5 group at \"{}\" because "
                                    "\"{}\" exists and is not a group.",
                                    rPrefix.string(),
                                    groupName))
                    group = group.openGroup(groupName.c_str());
                } else {
                    //group = group.createGroup(groupName.c_str());
                    auto groupProperties = H5Pcreate(H5P_GROUP_CREATE);
                    CIE_CHECK_FOR_HDF5_ERROR(H5Pcreate, groupProperties)
                    H5Pset_link_creation_order(groupProperties,
                                               H5P_CRT_ORDER_TRACKED |
                                                   H5P_CRT_ORDER_INDEXED);
                    const auto groupCreationReturn =
                        H5Gcreate(group.getId(),
                                  groupName.c_str(),
                                  H5P_DEFAULT,
                                  groupProperties,
                                  H5P_DEFAULT);
                    CIE_CHECK_FOR_HDF5_ERROR(H5Gcreate, groupCreationReturn);
                    H5Pclose(groupProperties);
                    group = group.openGroup(groupName.c_str());
                }
            } // for rComponent in rPrefix

            return group;
        CIE_END_EXCEPTION_TRACING
    }

    void link(Ref<const Prefix> rSource, Ref<const Prefix> rTarget) {
        CIE_BEGIN_EXCEPTION_TRACING
            this->makeGroup(rSource.parent_path());
            const auto& rSourceString = rSource.string();
            std::string source;
            std::copy(rSourceString.begin(),
                      rSourceString.end(),
                      std::back_inserter(source));

            const auto& rTargetString = rTarget.string();
            std::string target;
            std::copy(rTargetString.begin(),
                      rTargetString.end(),
                      std::back_inserter(target));

            const auto errorCode = H5Lcreate_soft(target.c_str(),
                                                  file.getId(),
                                                  source.c_str(),
                                                  H5P_DEFAULT,
                                                  H5P_DEFAULT);
            CIE_CHECK_FOR_HDF5_ERROR(H5Lcreate_soft, errorCode)
        CIE_END_EXCEPTION_TRACING
    }

    template <H5EntityLike TEntity>
    static void writeAttribute(Ref<TEntity> rEntity,
                               Ref<const std::string> rName,
                               std::string_view value) {
        CIE_BEGIN_EXCEPTION_TRACING
            H5::StrType stringType(H5::PredType::C_S1, value.size());
            //stringType.setStrpad(H5T_STR_NULLTERM);
            H5::DataSpace dataSpace(H5S_SCALAR);
            H5::Attribute attribute =
                rEntity.createAttribute(rName.c_str(), stringType, dataSpace);
            attribute.write(stringType, value.data());
        CIE_END_EXCEPTION_TRACING
    }

    template <H5EntityLike TEntity, class TValue>
    static void writeAttribute(Ref<TEntity> rEntity,
                               Ref<const std::string> rName,
                               std::span<const TValue> value) {
        CIE_BEGIN_EXCEPTION_TRACING
            const auto h5Type = getH5Type<TValue>();
            std::array<hsize_t, 1> shape{value.size()};
            H5::DataSpace dataSpace(shape.size(), shape.data());
            H5::Attribute attribute =
                rEntity.createAttribute(rName.c_str(), h5Type, dataSpace);
            attribute.write(h5Type, value.data());
        CIE_END_EXCEPTION_TRACING
    }

    H5::H5File file;
}; // struct Impl

VTKHDF::Output::Output()
    : Output("output.vtkhdf") {}

VTKHDF::Output::Output(Ref<const std::filesystem::path> rPath)
    : _pImpl(new Impl(rPath)) {}

VTKHDF::Output::~Output() = default;

void VTKHDF::Output::makeGroup(Ref<const Prefix> rPrefix) {
    _pImpl->makeGroup(rPrefix);
}

void VTKHDF::Output::link(Ref<const Prefix> rSource,
                          Ref<const Prefix> rTarget) {
    _pImpl->link(rSource, rTarget);
}

void VTKHDF::Output::writeAttribute(Ref<const Prefix> rPrefix,
                                    Ref<const std::string> rName,
                                    std::string_view value) {
    CIE_BEGIN_EXCEPTION_TRACING
        std::visit(
            [&](auto entity) -> void {
                _pImpl->writeAttribute(entity, rName, value);
            },
            find(rPrefix, _pImpl->file));
    CIE_END_EXCEPTION_TRACING
}

template <class T>
void VTKHDF::Output::writeAttribute(Ref<const Prefix> rPrefix,
                                    Ref<const std::string> rName,
                                    std::span<const T> value) {
    CIE_BEGIN_EXCEPTION_TRACING
        std::visit(
            [&](auto entity) -> void {
                _pImpl->writeAttribute(entity, rName, value);
            },
            find(rPrefix, _pImpl->file));
    CIE_END_EXCEPTION_TRACING
}

template <class TValue, unsigned Dimension>
void VTKHDF::Output::writeDataset(
    Ref<const Prefix> rPrefix,
    std::array<const std::size_t, Dimension> shape,
    std::span<const TValue> data) {
    CIE_BEGIN_EXCEPTION_TRACING
        std::vector<hsize_t> shapeCopy(shape.begin(), shape.end());
        std::string name;
        const auto& rStem = rPrefix.filename().string();
        std::copy(rStem.begin(), rStem.end(), std::back_inserter(name));

        auto valueType = getH5Type<TValue>();
        H5::DataSpace dataSpace(shapeCopy.size(), shapeCopy.data());
        H5::Group parent = findGroup(rPrefix.parent_path(), _pImpl->file);

        H5::DSetCreatPropList properties;

        if (!data.empty())
            properties.setChunk(shapeCopy.size(), shapeCopy.data());

        H5::DataSet dataset = parent.createDataSet(
            name.c_str(), valueType, dataSpace, properties);

        if (!data.empty())
            dataset.write(data.data(), valueType);
    CIE_END_EXCEPTION_TRACING
}

template <class T, unsigned D>
void VTKHDF::Output::writePointCloud(
    std::string_view groupName,
    std::span<const T> coordinates,
    std::optional<std::array<std::size_t, D>> maybeGridResolution) {
    CIE_BEGIN_EXCEPTION_TRACING
        const Prefix groupPrefix = Prefix("/VTKHDF") / groupName;
        H5::Group group = _pImpl->makeGroup(groupPrefix);

        CIE_BEGIN_EXCEPTION_TRACING
            _pImpl->writeAttribute(group, "Type", "UnstructuredGrid");
            const std::array<int, 2> version{2, 4};
            _pImpl->writeAttribute<H5::Group, int>(group, "Version", version);
        CIE_END_EXCEPTION_TRACING

        const std::size_t pointCount = coordinates.size() / D;
        const std::size_t cellCount =
            maybeGridResolution.has_value()
                ? std::accumulate(maybeGridResolution->begin(),
                                  maybeGridResolution->end(),
                                  1ul,
                                  [](std::size_t left, std::size_t right) {
                                      return left * (right - 1);
                                  })
                : 0ul;
        const std::size_t pointsPerCell = cellCount ? intPow(2, D) : 1ul;

        CIE_CHECK(!cellCount ||
                      pointCount ==
                          std::accumulate(maybeGridResolution.value().begin(),
                                          maybeGridResolution.value().end(),
                                          1ul,
                                          std::multiplies<std::size_t>()),
                  "")

        if (cellCount) {
            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfCells", {1}, {&cellCount, 1});

            const std::size_t topologySize = cellCount * pointsPerCell;
            this->writeDataset<std::size_t, 1>(groupPrefix /
                                                   "NumberOfConnectivityIds",
                                               {1},
                                               {&topologySize, 1});
        } /*if cellCount*/ else {
            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfCells", {1}, {&pointCount, 1});
            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfConnectivityIds", {1}, {&pointCount, 1});
        } // if cellCount else

        this->writeDataset<std::size_t, 1>(
            groupPrefix / "NumberOfPoints", {1}, {&pointCount, 1});

        if (cellCount) {
            std::array<std::size_t, D> cellResolution;
            std::transform(maybeGridResolution.value().begin(),
                           maybeGridResolution.value().end(),
                           cellResolution.begin(),
                           [](std::size_t in) { return in - 1; });

            std::vector<int> topology(cellCount * pointsPerCell);
            std::array<std::size_t, D> state;
            std::fill(state.begin(), state.end(), 0ul);

            auto itTopology = topology.begin();
            do {
                // Define its topology.
                if constexpr (D == 1) {
                    *itTopology++ = state[0];
                    *itTopology++ = state[0] + 1;
                } else if constexpr (D == 2) {
                    *itTopology++ =
                        (state[0]) + (cellResolution[0] + 1) * (state[1]);
                    *itTopology++ =
                        (state[0] + 1) + (cellResolution[0] + 1) * (state[1]);
                    *itTopology++ = (state[0] + 1) +
                                    (cellResolution[0] + 1) * (state[1] + 1);
                    *itTopology++ =
                        (state[0]) + (cellResolution[0] + 1) * (state[1] + 1);
                } else if constexpr (D == 3) {
                    *itTopology++ =
                        (state[0]) +
                        (cellResolution[1] + 1) *
                            ((state[1]) + (cellResolution[0] + 1) * (state[2]));
                    *itTopology++ =
                        (state[0] + 1) +
                        (cellResolution[1] + 1) *
                            ((state[1]) + (cellResolution[0] + 1) * (state[2]));
                    *itTopology++ = (state[0] + 1) +
                                    (cellResolution[1] + 1) *
                                        ((state[1] + 1) +
                                         (cellResolution[0] + 1) * (state[2]));
                    *itTopology++ =
                        (state[0]) + (cellResolution[1] + 1) *
                                         ((state[1] + 1) +
                                          (cellResolution[0] + 1) * (state[2]));
                    *itTopology++ =
                        (state[0]) + (cellResolution[1] + 1) *
                                         ((state[1]) + (cellResolution[0] + 1) *
                                                           (state[2] + 1));
                    *itTopology++ = (state[0] + 1) +
                                    (cellResolution[1] + 1) *
                                        ((state[1]) + (cellResolution[0] + 1) *
                                                          (state[2] + 1));
                    *itTopology++ =
                        (state[0] + 1) +
                        (cellResolution[1] + 1) *
                            ((state[1] + 1) +
                             (cellResolution[0] + 1) * (state[2] + 1));
                    *itTopology++ = (state[0]) + (cellResolution[1] + 1) *
                                                     ((state[1] + 1) +
                                                      (cellResolution[0] + 1) *
                                                          (state[2] + 1));
                } else
                    static_assert(D == 1, "unsupported dimension");
            } while (maths::OuterProduct<D>::next(cellResolution.data(),
                                                  state.data()));

            this->writeDataset<int, 1>(
                groupPrefix / "Connectivity", {topology.size()}, topology);

            std::vector<int> offsets(cellCount + 1);
            for (std::size_t iCell = 0ul; iCell < cellCount + 1; ++iCell)
                offsets[iCell] = iCell * pointsPerCell;
            this->writeDataset<int, 1>(
                groupPrefix / "Offsets", {offsets.size()}, offsets);

            std::vector<std::uint8_t> types(pointCount);
            std::uint8_t topologyType = 0;
            if constexpr (D == 1) {
                topologyType = /*VTK_LINE*/ 3;
            } else if constexpr (D == 2) {
                topologyType = /*VTK_QUAD*/ 9;
            } else if constexpr (D == 3) {
                topologyType = /*VTK_HEXAHEDRON*/ 12;
            } else
                static_assert(D == 1, "unsupported dimension");
            std::fill(types.begin(), types.end(), topologyType);
            this->writeDataset<std::uint8_t, 1>(
                groupPrefix / "Types", {types.size()}, types);
        } /*if cellCount*/ else {
            std::vector<int> connectivity(pointCount);
            this->writeDataset<int, 1>(groupPrefix / "Connectivity",
                                       {connectivity.size()},
                                       connectivity);

            connectivity.push_back(pointCount);
            this->writeDataset<int, 1>(
                groupPrefix / "Offsets", {connectivity.size()}, connectivity);

            std::vector<std::uint8_t> types(pointCount);
            std::fill(types.begin(), types.end(), static_cast<std::uint8_t>(1));
            this->writeDataset<std::uint8_t, 1>(
                groupPrefix / "Types", {types.size()}, types);
        } // if cellCount else

        CIE_BEGIN_EXCEPTION_TRACING
            const std::array<hsize_t, 2> shape{pointCount, 3};
            const char* pName = "Points";
            auto valueType = getH5Type<T>();
            H5::DataSpace dataSpace(shape.size(), shape.data());

            H5::DSetCreatPropList properties;
            properties.setChunk(shape.size(), shape.data());

            H5::DataSet dataset =
                group.createDataSet(pName, valueType, dataSpace, properties);

            if (!coordinates.empty()) {
                std::vector<T> column(pointCount);
                const std::size_t componentCount =
                    coordinates.size() / pointCount;

                for (hsize_t d = 0ul; d < 3; ++d) {
                    std::array<hsize_t, 2> offset{0, d}, count{pointCount, 1};
                    dataSpace.selectHyperslab(
                        H5S_SELECT_SET, count.data(), offset.data());
                    std::array<hsize_t, 2> memorySpaceShape{pointCount, 1};
                    H5::DataSpace memorySpace(memorySpaceShape.size(),
                                              memorySpaceShape.data());

                    if (d < D) {
                        for (std::size_t iPoint = 0ul; iPoint < pointCount;
                             ++iPoint)
                            column[iPoint] =
                                coordinates[componentCount * iPoint + d];
                    } else {
                        std::fill(
                            column.begin(), column.end(), static_cast<T>(0));
                    }

                    dataset.write(
                        column.data(), valueType, memorySpace, dataSpace);
                }
            }
        CIE_END_EXCEPTION_TRACING

        CIE_BEGIN_EXCEPTION_TRACING
            this->makeGroup(Prefix("/VTKHDF") / "Assembly" / groupName);
            this->link(Prefix("/VTKHDF") / "Assembly" / groupName / groupName,
                       groupPrefix);
        CIE_END_EXCEPTION_TRACING

    CIE_END_EXCEPTION_TRACING
}

template <class TValue>
void VTKHDF::Output::writeFieldVariables(
    std::string_view groupName,
    Ref<const std::vector<std::tuple<std::string,
                                     std::vector<std::size_t>,
                                     std::span<const TValue>>>>
        fieldVariables) {
    CIE_BEGIN_EXCEPTION_TRACING
        const Prefix groupPrefix = Prefix("/VTKHDF") / groupName / "PointData";
        this->makeGroup(groupPrefix);
        for (const auto& [rName, rShape, rValues] : fieldVariables) {
            switch (rShape.size()) {
            case 0:
                this->writeDataset<TValue, 1>(
                    groupPrefix / rName, {rValues.size()}, rValues);
                break;
            case 1:
                this->writeDataset<TValue, 2>(
                    groupPrefix / rName,
                    {rValues.size() / rShape.front(), rShape.front()},
                    rValues);
                break;
            default:
                CIE_THROW(Exception,
                          "unhandled field variable array rank "
                              << rShape.size())
            }
        } // for rName, rShape, rValues in fieldVariables
    CIE_END_EXCEPTION_TRACING
}

template <class TValue>
void VTKHDF::Output::writeCellVariables(
    std::string_view groupName,
    std::vector<std::tuple<std::string,
                           std::vector<std::size_t>,
                           std::span<const TValue>>> cellVariables) {
    CIE_BEGIN_EXCEPTION_TRACING
        const Prefix groupPrefix = Prefix("/VTKHDF") / groupName / "CellData";
        CIE_BEGIN_EXCEPTION_TRACING
            this->makeGroup(groupPrefix);
        CIE_END_EXCEPTION_TRACING

        for (const auto& [rName, rShape, rValues] : cellVariables) {
            const std::size_t componentCount =
                std::accumulate(rShape.begin(),
                                rShape.end(),
                                1ul,
                                std::multiplies<std::size_t>());
            const std::size_t cellCount = rValues.size() / componentCount;
            CIE_CHECK(cellCount * componentCount == rValues.size(),
                      std::format("expecting cell array \"{}\" to be of size "
                                  "{}, but has {} components",
                                  rName,
                                  cellCount * componentCount,
                                  rValues.size()))

            switch (rShape.size()) {
            case 0:
                this->writeDataset<TValue, 1>(
                    groupPrefix / rName, {cellCount}, rValues);
                break;
            case 1:
                this->writeDataset<TValue, 2>(
                    groupPrefix / rName, {cellCount, componentCount}, rValues);
                break;
            default:
                CIE_THROW(Exception,
                          "unexpected cell variable array rank "
                              << rShape.size())
            }; // switch rShape.size()
        } // for rName, rShape, rValues in cellVariables
    CIE_END_EXCEPTION_TRACING
}

template <class TValue, unsigned Dimension>
void VTKHDF::Output::writeSTL(std::string_view groupName,
                              std::span<const TValue> triangles) {
    CIE_CHECK(
        triangles.size() % (3 * Dimension) == 0,
        std::format(
            "expecting STL data to consist of triangles defined by 3 corners, "
            "each with {} components, but got an array of size {}",
            Dimension,
            triangles.size()))

    CIE_BEGIN_EXCEPTION_TRACING
        const Prefix groupPrefix = Prefix("/VTKHDF") / groupName;
        H5::Group group = _pImpl->makeGroup(groupPrefix);

        CIE_BEGIN_EXCEPTION_TRACING
            _pImpl->writeAttribute(group, "Type", "UnstructuredGrid");
            const std::array<int, 2> version{2, 4};
            _pImpl->writeAttribute<H5::Group, int>(group, "Version", version);
        CIE_END_EXCEPTION_TRACING

        const std::size_t pointCount = triangles.size() / Dimension;
        const std::size_t cellCount = pointCount / 3;
        const std::size_t pointsPerCell = 3;

        CIE_BEGIN_EXCEPTION_TRACING
            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfCells", {1}, {&cellCount, 1});

            const std::size_t topologySize = cellCount * pointsPerCell;
            this->writeDataset<std::size_t, 1>(groupPrefix /
                                                   "NumberOfConnectivityIds",
                                               {1},
                                               {&topologySize, 1});

            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfPoints", {1}, {&pointCount, 1});
        CIE_END_EXCEPTION_TRACING

        if (cellCount) {
            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> topology(cellCount * pointsPerCell);
                std::iota(
                    topology.begin(), topology.end(), static_cast<int>(0));
                this->writeDataset<int, 1>(
                    groupPrefix / "Connectivity", {topology.size()}, topology);
            CIE_END_EXCEPTION_TRACING

            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> offsets(cellCount + 1);
                for (std::size_t iCell = 0ul; iCell < cellCount + 1; ++iCell)
                    offsets[iCell] = iCell * pointsPerCell;
                this->writeDataset<int, 1>(
                    groupPrefix / "Offsets", {offsets.size()}, offsets);
            CIE_END_EXCEPTION_TRACING

            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<std::uint8_t> types(pointCount);
                const std::uint8_t topologyType = 5; // <== triangle
                std::fill(types.begin(), types.end(), topologyType);
                this->writeDataset<std::uint8_t, 1>(
                    groupPrefix / "Types", {types.size()}, types);
            CIE_END_EXCEPTION_TRACING
        } /*if cellCount*/ else {
            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> connectivity(pointCount);
                this->writeDataset<int, 1>(groupPrefix / "Connectivity",
                                           {connectivity.size()},
                                           connectivity);

                connectivity.push_back(pointCount);
                this->writeDataset<int, 1>(groupPrefix / "Offsets",
                                           {connectivity.size()},
                                           connectivity);

                std::vector<std::uint8_t> types(pointCount);
                std::fill(
                    types.begin(), types.end(), static_cast<std::uint8_t>(1));
                this->writeDataset<std::uint8_t, 1>(
                    groupPrefix / "Types", {types.size()}, types);
            CIE_END_EXCEPTION_TRACING
        } // if cellCount else

        CIE_BEGIN_EXCEPTION_TRACING
            const std::array<hsize_t, 2> shape{pointCount, 3};
            const char* pName = "Points";
            auto valueType = getH5Type<TValue>();
            H5::DataSpace dataSpace(shape.size(), shape.data());

            H5::DSetCreatPropList properties;
            properties.setChunk(shape.size(), shape.data());

            H5::DataSet dataset =
                group.createDataSet(pName, valueType, dataSpace, properties);

            if (!triangles.empty()) {
                std::vector<TValue> column(pointCount);
                const std::size_t componentCount = Dimension;

                for (hsize_t d = 0ul; d < 3; ++d) {
                    std::array<hsize_t, 2> offset{0, d}, count{pointCount, 1};
                    dataSpace.selectHyperslab(
                        H5S_SELECT_SET, count.data(), offset.data());
                    std::array<hsize_t, 2> memorySpaceShape{pointCount, 1};
                    H5::DataSpace memorySpace(memorySpaceShape.size(),
                                              memorySpaceShape.data());

                    if (d < Dimension) {
                        for (std::size_t iPoint = 0ul; iPoint < pointCount;
                             ++iPoint)
                            column[iPoint] =
                                triangles[componentCount * iPoint + d];
                    } else {
                        std::fill(column.begin(),
                                  column.end(),
                                  static_cast<TValue>(0));
                    }

                    dataset.write(
                        column.data(), valueType, memorySpace, dataSpace);
                }
            }
        CIE_END_EXCEPTION_TRACING

        CIE_BEGIN_EXCEPTION_TRACING
            this->makeGroup(Prefix("/VTKHDF") / "Assembly" / groupName);
            this->link(Prefix("/VTKHDF") / "Assembly" / groupName / groupName,
                       groupPrefix);
        CIE_END_EXCEPTION_TRACING
    CIE_END_EXCEPTION_TRACING
}

template <class TValue, unsigned Dimension>
void VTKHDF::Output::writeSegments(std::string_view groupName,
                                   std::span<const TValue> segments) {
    CIE_CHECK(segments.size() % (2 * Dimension) == 0,
              std::format(
                  "expecting line segment data to consist of pairs of points, "
                  "each with {} components, but got an array of size {}",
                  Dimension,
                  segments.size()))

    CIE_BEGIN_EXCEPTION_TRACING
        const Prefix groupPrefix = Prefix("/VTKHDF") / groupName;
        H5::Group group = _pImpl->makeGroup(groupPrefix);

        CIE_BEGIN_EXCEPTION_TRACING
            _pImpl->writeAttribute(group, "Type", "UnstructuredGrid");
            const std::array<int, 2> version{2, 4};
            _pImpl->writeAttribute<H5::Group, int>(group, "Version", version);
        CIE_END_EXCEPTION_TRACING

        const std::size_t pointCount = segments.size() / Dimension;
        const std::size_t cellCount = pointCount / 2;
        const std::size_t pointsPerCell = 2;

        CIE_BEGIN_EXCEPTION_TRACING
            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfCells", {1}, {&cellCount, 1});

            const std::size_t topologySize = cellCount * pointsPerCell;
            this->writeDataset<std::size_t, 1>(groupPrefix /
                                                   "NumberOfConnectivityIds",
                                               {1},
                                               {&topologySize, 1});

            this->writeDataset<std::size_t, 1>(
                groupPrefix / "NumberOfPoints", {1}, {&pointCount, 1});
        CIE_END_EXCEPTION_TRACING

        if (cellCount) {
            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> topology(cellCount * pointsPerCell);
                std::iota(
                    topology.begin(), topology.end(), static_cast<int>(0));
                this->writeDataset<int, 1>(
                    groupPrefix / "Connectivity", {topology.size()}, topology);
            CIE_END_EXCEPTION_TRACING

            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> offsets(cellCount + 1);
                for (std::size_t iCell = 0ul; iCell < cellCount + 1; ++iCell)
                    offsets[iCell] = iCell * pointsPerCell;
                this->writeDataset<int, 1>(
                    groupPrefix / "Offsets", {offsets.size()}, offsets);
            CIE_END_EXCEPTION_TRACING

            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<std::uint8_t> types(pointCount);
                const std::uint8_t topologyType = 4; // <== VTK_LINE
                std::fill(types.begin(), types.end(), topologyType);
                this->writeDataset<std::uint8_t, 1>(
                    groupPrefix / "Types", {types.size()}, types);
            CIE_END_EXCEPTION_TRACING
        } /*if cellCount*/ else {
            CIE_BEGIN_EXCEPTION_TRACING
                std::vector<int> connectivity(pointCount);
                this->writeDataset<int, 1>(groupPrefix / "Connectivity",
                                           {connectivity.size()},
                                           connectivity);

                connectivity.push_back(pointCount);
                this->writeDataset<int, 1>(groupPrefix / "Offsets",
                                           {connectivity.size()},
                                           connectivity);

                std::vector<std::uint8_t> types(pointCount);
                std::fill(
                    types.begin(), types.end(), static_cast<std::uint8_t>(1));
                this->writeDataset<std::uint8_t, 1>(
                    groupPrefix / "Types", {types.size()}, types);
            CIE_END_EXCEPTION_TRACING
        } // if cellCount else

        CIE_BEGIN_EXCEPTION_TRACING
            const std::array<hsize_t, 2> shape{pointCount, 3};
            const char* pName = "Points";
            auto valueType = getH5Type<TValue>();
            H5::DataSpace dataSpace(shape.size(), shape.data());

            H5::DSetCreatPropList properties;
            properties.setChunk(shape.size(), shape.data());

            H5::DataSet dataset =
                group.createDataSet(pName, valueType, dataSpace, properties);

            if (!segments.empty()) {
                std::vector<TValue> column(pointCount);
                const std::size_t componentCount = Dimension;

                for (hsize_t d = 0ul; d < 3; ++d) {
                    std::array<hsize_t, 2> offset{0, d}, count{pointCount, 1};
                    dataSpace.selectHyperslab(
                        H5S_SELECT_SET, count.data(), offset.data());
                    std::array<hsize_t, 2> memorySpaceShape{pointCount, 1};
                    H5::DataSpace memorySpace(memorySpaceShape.size(),
                                              memorySpaceShape.data());

                    if (d < Dimension) {
                        for (std::size_t iPoint = 0ul; iPoint < pointCount;
                             ++iPoint)
                            column[iPoint] =
                                segments[componentCount * iPoint + d];
                    } else {
                        std::fill(column.begin(),
                                  column.end(),
                                  static_cast<TValue>(0));
                    }

                    dataset.write(
                        column.data(), valueType, memorySpace, dataSpace);
                }
            }
        CIE_END_EXCEPTION_TRACING

        CIE_BEGIN_EXCEPTION_TRACING
            this->makeGroup(Prefix("/VTKHDF") / "Assembly" / groupName);
            this->link(Prefix("/VTKHDF") / "Assembly" / groupName / groupName,
                       groupPrefix);
        CIE_END_EXCEPTION_TRACING
    CIE_END_EXCEPTION_TRACING
}

    #define CIE_INSTANTIATE_VTKHDF(T)                                          \
        template void VTKHDF::Output::writeAttribute<T>(                       \
            Ref<const Prefix>, Ref<const std::string>, std::span<const T>);    \
        template void VTKHDF::Output::writeDataset<T, 1>(                      \
            Ref<const Prefix>,                                                 \
            std::array<const std::size_t, 1>,                                  \
            std::span<const T>);                                               \
        template void VTKHDF::Output::writeDataset<T, 2>(                      \
            Ref<const Prefix>,                                                 \
            std::array<const std::size_t, 2>,                                  \
            std::span<const T>);                                               \
        template void VTKHDF::Output::writeFieldVariables<T>(                  \
            std::string_view,                                                  \
            Ref<const std::vector<std::tuple<std::string,                      \
                                             std::vector<std::size_t>,         \
                                             std::span<const T>>>>);           \
        template void VTKHDF::Output::writeCellVariables<T>(                   \
            std::string_view,                                                  \
            std::vector<std::tuple<std::string,                                \
                                   std::vector<std::size_t>,                   \
                                   std::span<const T>>>);

CIE_INSTANTIATE_VTKHDF(int)
CIE_INSTANTIATE_VTKHDF(unsigned)
CIE_INSTANTIATE_VTKHDF(std::size_t)
CIE_INSTANTIATE_VTKHDF(std::uint8_t)
CIE_INSTANTIATE_VTKHDF(float)
CIE_INSTANTIATE_VTKHDF(double)
    #undef CIE_INSTANTIATE_VTKHDF

    #define CIE_INSTANTIATE_VTKHDF_INPUT(T)                                    \
        template void VTKHDF::Input::readAttribute<T>(                         \
            Ref<const VTKHDF::Input::Prefix>, std::span<T>) const;             \
        template void VTKHDF::Input::readDataset<T>(                           \
            Ref<const VTKHDF::Input::Prefix>, std::span<T>) const;

CIE_INSTANTIATE_VTKHDF_INPUT(int)
CIE_INSTANTIATE_VTKHDF_INPUT(unsigned)
CIE_INSTANTIATE_VTKHDF_INPUT(std::size_t)
CIE_INSTANTIATE_VTKHDF_INPUT(std::uint8_t)
CIE_INSTANTIATE_VTKHDF_INPUT(float)
CIE_INSTANTIATE_VTKHDF_INPUT(double)
    #undef CIE_INSTANTIATE_VTKHDF_INPUT

    #define CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(T, D)                           \
        template void VTKHDF::Output::writePointCloud<T, D>(                   \
            std::string_view,                                                  \
            std::span<const T>,                                                \
            std::optional<std::array<std::size_t, D>>);                        \
        template void VTKHDF::Output::writeSTL<T, D>(std::string_view,         \
                                                     std::span<const T>);      \
        template void VTKHDF::Output::writeSegments<T, D>(std::string_view,    \
                                                          std::span<const T>);

CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(float, 1)
CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(float, 2)
CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(float, 3)
CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(double, 1)
CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(double, 2)
CIE_INSTANTIATE_VTKHDF_POINT_CLOUD(double, 3)
    #undef CIE_INSTANTIATE_VTKHDF_POINT_CLOUD

} // namespace cie::io

#endif
