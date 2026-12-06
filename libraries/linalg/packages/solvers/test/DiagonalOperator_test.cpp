// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"
#include "packages/solvers/inc/DiagonalOperator.hpp"
#include "packages/utilities/inc/CSRView.hpp"

// --- STL Includes ---
#include <array>
#include <limits>
#include <memory>
#include <span>
#include <vector>


namespace cie::linalg {


CIE_TEST_CASE("Diagonal operator", "[solvers]")
{
    CIE_TEST_CASE_INIT("Diagonal operator")

    const std::vector<double> entries{4, 1, 1, 3, 1, 1, 2};
    const std::vector<int> columnIndices{0, 1, 0, 1, 2, 1, 2};
    const std::vector<int> rowExtents{0, 2, 5, 7};
    const CSRView<const double,const int> matrix(
        3,
        std::span<const int>(rowExtents),
        std::span<const int>(columnIndices),
        std::span<const double>(entries));

    const std::array<double,3> input{1.0, 2.0, 3.0};
    const std::array<double,3> inverseDiagonal{1.0 / 4.0, 1.0 / 3.0, 1.0 / 2.0};
    const std::array<double,4> inputScales{0.0, 1.0, -1.0, 2.5};
    const std::array<double,4> outputScales{0.0, 1.0, -1.0, 2.5};

    const auto run = [&] (Ref<DiagonalOperator<DefaultSpace<double>>> rOperator) -> void {
        for (const double inputScale : inputScales) {
            for (const double outputScale : outputScales) {
                const std::array<double,3> initial{10.0, 20.0, 30.0};
                std::array<double,3> output = initial;

                rOperator.product(
                    inputScale,
                    std::span<const double>(input),
                    outputScale,
                    std::span<double>(output));

                for (std::size_t i=0; i<output.size(); ++i) {
                    const double expected =
                        inputScale * initial[i]
                        + outputScale * input[i] * inverseDiagonal[i];
                    CIE_TEST_CHECK(output[i] == Approx(expected));
                } // for i in range(output.size())

                if (inputScale == 0.0) {
                    // When the target scale is zero, the previous target must not be read.
                    std::array<double,3> notRead;
                    notRead.fill(std::numeric_limits<double>::quiet_NaN());
                    rOperator.product(
                        0.0,
                        std::span<const double>(input),
                        outputScale,
                        std::span<double>(notRead));

                    for (std::size_t i=0; i<notRead.size(); ++i) {
                        const double expected = outputScale * input[i] * inverseDiagonal[i];
                        CIE_TEST_CHECK(notRead[i] == Approx(expected));
                    } // for i in range(notRead.size())
                } // if inputScale == 0
            } // for outputScale
        } // for inputScale
    }; // run

    {
        auto pSpace = std::make_shared<DefaultSpace<double>>();
        auto op = makeDiagonalOperator<double,int,double>(matrix, pSpace);
        run(op);
    }

    {
        mp::ThreadPoolBase pool(2);
        auto pSpace = std::make_shared<DefaultSpace<double>>(pool);
        auto op = makeDiagonalOperator<double,int,double>(matrix, pSpace);
        run(op);
    }
}


} // namespace cie::linalg
