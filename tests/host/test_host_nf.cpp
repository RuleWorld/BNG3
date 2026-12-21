#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "host_abi.h"
#include "NFcore/NFcore.hh"
#include "NFinput/NFinput_fromAst.hh"
#include "parser/ParseBngl.hpp"

namespace {

class NfHostClient {
public:
    NfHostClient() : ctx_(bng_host_open()) {
        REQUIRE(bng_host_abi() == BNG_HOST_ABI_VERSION);
        REQUIRE(ctx_ != 0);
    }
    ~NfHostClient() {
        bng_host_close(ctx_);
    }

    struct CallResult {
        std::string json;
        std::vector<std::vector<uint8_t>> rawBuffers;
    };

    CallResult call(const std::string& reqJson) {
        uint32_t respHandle = 0;
        const int32_t rc = bng_host_call(
            ctx_,
            reinterpret_cast<const uint8_t*>(reqJson.data()),
            static_cast<uint32_t>(reqJson.size()),
            &respHandle);
        REQUIRE(rc == BNG_HOST_OK);
        REQUIRE(respHandle != 0);

        CallResult out;
        uint32_t sz0 = 0;
        REQUIRE(bng_host_buffer_size(ctx_, respHandle, 0, &sz0) == BNG_HOST_OK);
        out.json.resize(sz0);
        if (sz0 > 0) {
            REQUIRE(bng_host_copy(
                        ctx_, respHandle, 0, 0,
                        reinterpret_cast<uint8_t*>(out.json.data()), sz0) == BNG_HOST_OK);
        }

        for (uint32_t idx = 1; idx < 8; ++idx) {
            uint32_t sz = 0;
            if (bng_host_buffer_size(ctx_, respHandle, idx, &sz) != BNG_HOST_OK) {
                break;
            }
            std::vector<uint8_t> buf(sz);
            if (sz > 0) {
                REQUIRE(bng_host_copy(ctx_, respHandle, idx, 0, buf.data(), sz) == BNG_HOST_OK);
            }
            out.rawBuffers.push_back(std::move(buf));
        }

        REQUIRE(bng_host_release(ctx_, respHandle) == BNG_HOST_OK);
        return out;
    }

    static std::vector<double> asDoubles(const std::vector<uint8_t>& bytes) {
        REQUIRE(bytes.size() % sizeof(double) == 0);
        std::vector<double> out(bytes.size() / sizeof(double));
        if (!bytes.empty()) {
            std::memcpy(out.data(), bytes.data(), bytes.size());
        }
        return out;
    }

private:
    uint32_t ctx_ = 0;
};

}  // namespace

TEST_CASE("bng3_nf hello provenance and ABI v1 contract", "[host][nf]") {
    NfHostClient client;
    auto res = client.call(R"({"op":"hello"})");
    REQUIRE(res.json.find("\"ok\":true") != std::string::npos);
    REQUIRE(res.json.find("\"module_kind\":\"bng3_nf\"") != std::string::npos);
    REQUIRE(res.json.find("\"network_free\":true") != std::string::npos);
    REQUIRE(res.json.find("\"engine_core\":\"nfcore\"") != std::string::npos);
    REQUIRE(res.json.find("\"xml_bypassed\":true") != std::string::npos);
    REQUIRE(res.json.find("\"fallback_used\":false") != std::string::npos);
}

TEST_CASE("bng3_nf seed parity matches direct NFinput_fromAst + NFcore::System", "[host][nf]") {
    const std::string polymerBngl =
        "begin model\n"
        "begin parameters\n"
        "  kp 0.01\n"
        "  km 0.1\n"
        "end parameters\n"
        "begin molecule types\n"
        "  A(l,r)\n"
        "end molecule types\n"
        "begin seed species\n"
        "  A(l,r) 50\n"
        "end seed species\n"
        "begin observables\n"
        "  Molecules FreeEnds A(l)\n"
        "  Molecules Bonds A(l!+)\n"
        "end observables\n"
        "begin reaction rules\n"
        "  A(r) + A(l) <-> A(r!1).A(l!1) kp, km\n"
        "end reaction rules\n"
        "end model\n";

    // Run via host ABI
    NfHostClient client;
    auto hostRes = client.call(
        "{\"op\":\"nf_run\",\"t_start\":0,\"t_end\":5,\"n_steps\":10,"
        "\"seed\":42,\"utl\":5,\"gml\":10000,\"cb\":true,"
        "\"bngl_source\":\"begin model\\nbegin parameters\\n  kp 0.01\\n  km 0.1\\nend parameters\\nbegin molecule types\\n  A(l,r)\\nend molecule types\\nbegin seed species\\n  A(l,r) 50\\nend seed species\\nbegin observables\\n  Molecules FreeEnds A(l)\\n  Molecules Bonds A(l!+)\\nend observables\\nbegin reaction rules\\n  A(r) + A(l) <-> A(r!1).A(l!1) kp, km\\nend reaction rules\\nend model\\n\"}");
    REQUIRE(hostRes.json.find("\"ok\":true") != std::string::npos);
    REQUIRE(hostRes.json.find("\"sample_count\":11") != std::string::npos);
    REQUIRE(hostRes.rawBuffers.size() == 2);
    const auto hostTimes = NfHostClient::asDoubles(hostRes.rawBuffers[0]);
    const auto hostObs = NfHostClient::asDoubles(hostRes.rawBuffers[1]);
    REQUIRE(hostTimes.size() == 11);
    REQUIRE(hostObs.size() == 22);

    // Run direct NFcore::System oracle with identical seed=42
    auto model = bng::parser::parseModelSource(polymerBngl, "oracle.bngl");
    REQUIRE(model != nullptr);
    int suggestedUtl = -1;
    std::unique_ptr<NFcore::System> sys(NFinput::buildSystemFromAst(
        *model, true, true, 10000, false, suggestedUtl));
    REQUIRE(sys != nullptr);
    sys->setEvaluateComplexScopedLocalFunctions(true);
    sys->useConnectivityFlag(false);
    sys->setUniversalTraversalLimit(5);
    sys->setCurrentTime(0.0);
    sys->seedRNG(42);
    sys->prepareForSimulation();

    std::vector<double> oracleObs(22, 0.0);
    auto recordAt = [&](std::size_t row) {
        std::size_t col = 0;
        for (auto* obs : sys->getObsToOutput()) {
            if (obs) {
                oracleObs[col * 11 + row] = static_cast<double>(obs->getCount());
                ++col;
            }
        }
    };
    recordAt(0);
    for (std::size_t step = 1; step <= 10; ++step) {
        sys->stepTo(static_cast<double>(step) * 0.5);
        recordAt(step);
    }

    for (std::size_t i = 0; i < 22; ++i) {
        REQUIRE(hostObs[i] == oracleObs[i]);
    }
}

TEST_CASE("bng3_nf fails closed on HOST_FS_UNSUPPORTED and unsupported NF options", "[host][nf]") {
    NfHostClient client;

    // File-backed TFUN
    auto tfun = client.call(R"({
        "op": "nf_run",
        "t_end": 1.0,
        "n_steps": 5,
        "bngl_source": "begin model\nbegin functions\n  f(x) = tfun('bad.tfun', x)\nend functions\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin reaction rules\n  A() -> 0 f(time)\nend reaction rules\nend model\n"
    })");
    REQUIRE(tfun.json.find("\"ok\":false") != std::string::npos);
    REQUIRE(tfun.json.find("\"HOST_FS_UNSUPPORTED\"") != std::string::npos);

    // binary_output rejected
    auto binOut = client.call(R"({
        "op": "nf_run",
        "t_end": 1.0,
        "n_steps": 5,
        "binary_output": true,
        "bngl_source": "begin model\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin reaction rules\n  A() -> 0 1\nend reaction rules\nend model\n"
    })");
    REQUIRE(binOut.json.find("\"HOST_FS_UNSUPPORTED\"") != std::string::npos);

    // stop_if rejected on NFsim
    auto stopIf = client.call(R"({
        "op": "nf_run",
        "t_end": 1.0,
        "n_steps": 5,
        "stop_if": "A_obs < 5",
        "bngl_source": "begin model\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin observables\n  Molecules A_obs A()\nend observables\nbegin reaction rules\n  A() -> 0 1\nend reaction rules\nend model\n"
    })");
    REQUIRE(stopIf.json.find("\"status\":\"unsupported\"") != std::string::npos);
}

TEST_CASE("bng3_nf executes engine=nfnext and engine=auto with ABI v1 buffers", "[host][nf]") {
    NfHostClient client;

    // 1. Explicit engine='nfnext' with Sat rate law and equilibration
    auto nfnextRes = client.call(R"({
        "op": "nf_run",
        "engine": "nfnext",
        "t_start": 0.0,
        "t_end": 2.0,
        "n_steps": 4,
        "seed": 42,
        "equil": 0.5,
        "bngl_source": "begin model\nbegin parameters\n  kcat 2.0\n  Km 25.0\nend parameters\nbegin molecule types\n  S()\n  P()\nend molecule types\nbegin seed species\n  S() 100\n  P() 0\nend seed species\nbegin observables\n  Molecules St S()\n  Molecules Pt P()\nend observables\nbegin reaction rules\n  S() -> P() Sat(kcat, Km)\nend reaction rules\nend model\n"
    })");
    REQUIRE(nfnextRes.json.find("\"ok\":true") != std::string::npos);
    REQUIRE(nfnextRes.json.find("\"engine_core\":\"nfnext\"") != std::string::npos);
    REQUIRE(nfnextRes.json.find("\"sample_count\":5") != std::string::npos);
    REQUIRE(nfnextRes.rawBuffers.size() == 2);
    const auto times = NfHostClient::asDoubles(nfnextRes.rawBuffers[0]);
    const auto obs = NfHostClient::asDoubles(nfnextRes.rawBuffers[1]);
    REQUIRE(times.size() == 5);
    REQUIRE(obs.size() == 10);
    // Conservation: S + P == 100 at all time points
    for (std::size_t i = 0; i < 5; ++i) {
        REQUIRE(obs[i] + obs[5 + i] == 100.0);
    }

    // 2. engine='auto' dispatches clean models to nfnext
    auto autoRes = client.call(R"({
        "op": "nf_run",
        "engine": "auto",
        "t_start": 0.0,
        "t_end": 1.0,
        "n_steps": 2,
        "seed": 7,
        "bngl_source": "begin model\nbegin parameters\n  k 0.5\nend parameters\nbegin molecule types\n  A(s~u~p)\nend molecule types\nbegin seed species\n  A(s~u) 40\nend seed species\nbegin observables\n  Molecules Ap A(s~p)\nend observables\nbegin reaction rules\n  A(s~u) -> A(s~p) k\nend reaction rules\nend model\n"
    })");
    REQUIRE(autoRes.json.find("\"ok\":true") != std::string::npos);
    REQUIRE(autoRes.json.find("\"engine_core\":\"nfnext\"") != std::string::npos);

    // 3. Explicit engine='nfnext' rejects NFcore-only utl without silent fallback
    auto utlRes = client.call(R"({
        "op": "nf_run",
        "engine": "nfnext",
        "t_end": 1.0,
        "n_steps": 2,
        "utl": 3,
        "bngl_source": "begin model\nbegin parameters\n  k 0.5\nend parameters\nbegin molecule types\n  A()\nend molecule types\nbegin seed species\n  A() 10\nend seed species\nbegin reaction rules\n  A() -> 0 k\nend reaction rules\nend model\n"
    })");
    REQUIRE(utlRes.json.find("\"ok\":false") != std::string::npos);
    REQUIRE(utlRes.json.find("\"status\":\"unsupported\"") != std::string::npos);
}
