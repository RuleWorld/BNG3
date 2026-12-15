#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

extern "C" {
uint32_t bng_host_abi(void);
uint32_t bng_host_open(void);
int32_t bng_host_call(uint32_t ctx, const uint8_t* req, uint32_t len,
                      uint32_t* response);
int32_t bng_host_buffer_size(uint32_t ctx, uint32_t response, uint32_t buffer,
                             uint32_t* out_size);
int32_t bng_host_copy(uint32_t ctx, uint32_t response, uint32_t buffer,
                      uint32_t offset, uint8_t* dst, uint32_t n);
int32_t bng_host_release(uint32_t ctx, uint32_t handle);
void bng_host_close(uint32_t ctx);
}

namespace {

void require(bool cond, const std::string& msg) {
    if (!cond) {
        throw std::runtime_error("FAIL: " + msg);
    }
}

std::string readJson(uint32_t ctx, uint32_t resp) {
    uint32_t sz = 0;
    require(bng_host_buffer_size(ctx, resp, 0, &sz) == 0, "buffer_size(0)");
    std::string out(sz, '\0');
    require(bng_host_copy(ctx, resp, 0, 0,
                          reinterpret_cast<uint8_t*>(out.data()), sz) == 0,
            "copy(0)");
    return out;
}

std::vector<double> readDoubles(uint32_t ctx, uint32_t resp, uint32_t buf) {
    uint32_t sz = 0;
    require(bng_host_buffer_size(ctx, resp, buf, &sz) == 0,
            "buffer_size(" + std::to_string(buf) + ")");
    require(sz % sizeof(double) == 0, "double buffer alignment");
    std::vector<double> out(sz / sizeof(double));
    if (sz > 0) {
        require(bng_host_copy(ctx, resp, buf, 0,
                              reinterpret_cast<uint8_t*>(out.data()), sz) == 0,
                "copy(" + std::to_string(buf) + ")");
    }
    return out;
}

uint32_t callJson(uint32_t ctx, const std::string& reqJson) {
    uint32_t resp = 0;
    int32_t rc = bng_host_call(
        ctx, reinterpret_cast<const uint8_t*>(reqJson.data()),
        static_cast<uint32_t>(reqJson.size()), &resp);
    require(rc == 0, "bng_host_call returned " + std::to_string(rc));
    require(resp != 0, "response handle non-zero");
    return resp;
}

std::set<std::string> snapshotCwdEntries() {
    std::set<std::string> entries;
    for (const auto& entry :
         std::filesystem::directory_iterator(std::filesystem::current_path())) {
        entries.insert(entry.path().filename().string());
    }
    return entries;
}

}  // namespace

int main() {
    try {
        const auto beforeFiles = snapshotCwdEntries();

        require(bng_host_abi() == 0x00000001u, "ABI version == 0x00000001");
        uint32_t ctx = bng_host_open();
        require(ctx != 0, "open context");

        // 1. Hello handshake
        {
            uint32_t resp = callJson(ctx, R"({"op":"hello"})");
            std::string json = readJson(ctx, resp);
            require(json.find("\"status\":\"complete\"") != std::string::npos,
                    "hello complete: " + json);
            require(json.find("\"supportedMethods\":[\"cvode\"]") != std::string::npos,
                    "hello supportedMethods: " + json);
            require(bng_host_release(ctx, resp) == 0, "release hello");
            // Stale handle check
            require(bng_host_release(ctx, resp) == -2, "double release rejected");
            uint32_t sz = 0;
            require(bng_host_buffer_size(ctx, resp, 0, &sz) == -2,
                    "stale handle buffer_size rejected");
        }

        // 2. Analytic A -> B (A(0)=100, k=1, t_end=2.0, n_steps=20)
        {
            const std::string req = R"({
                "op": "smoke_run",
                "sourceName": "ab_decay.bngl",
                "method": "cvode",
                "tStart": 0.0,
                "tEnd": 2.0,
                "nSteps": 20,
                "rtol": 1e-9,
                "atol": 1e-12,
                "source": "begin model\nbegin parameters\n  k 1.0\nend parameters\nbegin molecule types\n  A()\n  B()\nend molecule types\nbegin seed species\n  A() 100\n  B() 0\nend seed species\nbegin observables\n  Molecules A_obs A()\n  Molecules B_obs B()\nend observables\nbegin reaction rules\n  A() -> B() k\nend reaction rules\nend model\n"
            })";
            uint32_t resp = callJson(ctx, req);
            std::string json = readJson(ctx, resp);
            require(json.find("\"status\":\"complete\"") != std::string::npos,
                    "A->B complete: " + json);
            require(json.find("\"method\":\"cvode\"") != std::string::npos,
                    "A->B method cvode: " + json);
            require(json.find("\"generationConverged\":true") != std::string::npos,
                    "A->B converged: " + json);
            require(json.find("\"speciesCount\":2") != std::string::npos,
                    "A->B speciesCount=2: " + json);
            require(json.find("\"reactionCount\":1") != std::string::npos,
                    "A->B reactionCount=1: " + json);
            require(json.find("\"sampleCount\":21") != std::string::npos,
                    "A->B sampleCount=21: " + json);
            require(json.find("\"reachedRequestedEnd\":true") != std::string::npos,
                    "A->B reachedRequestedEnd: " + json);

            const auto times = readDoubles(ctx, resp, 1);
            const auto species = readDoubles(ctx, resp, 2);
            const auto obs = readDoubles(ctx, resp, 3);
            require(times.size() == 21, "times.size()==21");
            require(species.size() == 42, "species.size()==42");
            require(obs.size() == 42, "obs.size()==42");
            require(std::abs(times.back() - 2.0) <= 1e-12, "finalTime == 2.0");

            double maxErrA = 0.0;
            double maxErrB = 0.0;
            double maxConsErr = 0.0;
            for (std::size_t i = 0; i < times.size(); ++i) {
                const double t = times[i];
                const double aRef = 100.0 * std::exp(-t);
                const double bRef = 100.0 * (1.0 - std::exp(-t));
                const double aObs = obs[0 * 21 + i];
                const double bObs = obs[1 * 21 + i];
                const double errA = std::abs(aObs - aRef);
                const double errB = std::abs(bObs - bRef);
                const double consErr = std::abs((aObs + bObs) - 100.0);
                maxErrA = std::max(maxErrA, errA);
                maxErrB = std::max(maxErrB, errB);
                maxConsErr = std::max(maxConsErr, consErr);
                require(errA <= 1e-8 + 1e-6 * std::abs(aRef),
                        "analytic A(t) tolerance exceeded");
                require(errB <= 1e-8 + 1e-6 * std::abs(bRef),
                        "analytic B(t) tolerance exceeded");
                require(consErr <= 1e-8, "conservation A+B=100 exceeded");
            }
            require(bng_host_release(ctx, resp) == 0, "release A->B");
            std::cout << "[native smoke] A->B CVODE PASS "
                      << "(maxErrA=" << maxErrA << ", maxErrB=" << maxErrB
                      << ", maxConsErr=" << maxConsErr << ")\n";
        }

        // 3. Real parse error
        {
            const std::string req = R"({
                "op": "smoke_run",
                "sourceName": "broken.bngl",
                "source": "begin model\nbegin reaction rules\n  A( -> ???\nend model\n"
            })";
            uint32_t resp = callJson(ctx, req);
            std::string json = readJson(ctx, resp);
            require(json.find("\"status\":\"failed\"") != std::string::npos &&
                        json.find("\"stage\":\"parse\"") != std::string::npos,
                    "parse error structured response: " + json);
            require(bng_host_release(ctx, resp) == 0, "release parse error");
        }

        // 4. Explicit unsupported method & host I/O option
        {
            uint32_t resp = callJson(ctx, R"({
                "op": "smoke_run",
                "method": "nfsim",
                "source": "begin model\nend model\n"
            })");
            std::string json = readJson(ctx, resp);
            require(json.find("\"status\":\"unsupported\"") != std::string::npos &&
                        json.find("\"errorCode\":\"UNSUPPORTED_METHOD\"") != std::string::npos,
                    "unsupported method: " + json);
            require(bng_host_release(ctx, resp) == 0, "release unsupported method");

            uint32_t respIo = callJson(ctx, R"({
                "op": "smoke_run",
                "method": "cvode",
                "saveProgress": true,
                "source": "begin model\nend model\n"
            })");
            std::string jsonIo = readJson(ctx, respIo);
            require(jsonIo.find("\"status\":\"unsupported\"") != std::string::npos &&
                        jsonIo.find("\"errorCode\":\"UNSUPPORTED_HOST_IO\"") != std::string::npos,
                    "unsupported host IO: " + jsonIo);
            require(bng_host_release(ctx, respIo) == 0, "release unsupported IO");
        }

        // 5. Numeric nonfiniteness / invalid option handling
        {
            uint32_t resp = callJson(ctx, R"({
                "op": "smoke_run",
                "method": "cvode",
                "tStart": 5.0,
                "tEnd": 1.0,
                "source": "begin model\nend model\n"
            })");
            std::string json = readJson(ctx, resp);
            require(json.find("\"status\":\"failed\"") != std::string::npos &&
                        json.find("\"errorCode\":\"INVALID_NUMERIC_OPTION\"") != std::string::npos,
                    "invalid numeric option: " + json);
            require(bng_host_release(ctx, resp) == 0, "release invalid numeric");
        }

        bng_host_close(ctx);
        // Closed context rejected
        require(bng_host_release(ctx, 1) == -1, "closed context rejected");

        // 6. Verify no ambient simulation files created in CWD
        const auto afterFiles = snapshotCwdEntries();
        require(beforeFiles == afterFiles,
                "No ambient files may be created in CWD during hosted smoke");

        std::cout << "[native smoke] ALL CHECKS PASSED\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << "\n";
        return 1;
    }
}
