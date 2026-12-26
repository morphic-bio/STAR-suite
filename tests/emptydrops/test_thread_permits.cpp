#include "ParallelTasks.h"
#include "AmbientSimulation.h"
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>

static void require(bool ok, const char* text) { if (!ok) throw std::runtime_error(text); }
int main() {
    scrna::ThreadPermitPool pool(4);
    {
        scrna::ThreadPermit base(pool);
        scrna::ScopedThreadPermits context(&pool);
        std::vector<std::unique_ptr<scrna::ThreadPermit>> held;
        for (int i=0;i<3;++i) held.emplace_back(new scrna::ThreadPermit(pool));
        std::atomic<bool> started(false), released(false);
        std::thread finishingGroup([&]() {
            while (!started.load()) std::this_thread::yield();
            held.clear(); released=true;
        });
        std::vector<unsigned> visits(80,0);
        std::atomic<unsigned> active(0), peak(0);
        size_t launched=0;
        scrna::parallelFor(visits.size(), 12, [&](size_t task,size_t worker) {
            require(scrna::currentThreadPermitPool()==&pool, "helper inherits the shared budget");
            if (task==0) {
                require(worker==0, "starts on its reserved worker with no spare permits");
                started=true;
                while (!released.load()) std::this_thread::yield();
            }
            unsigned now=++active, old=peak.load();
            while (old<now && !peak.compare_exchange_weak(old,now)) {}
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            ++visits[task];--active;
        }, &launched);
        finishingGroup.join();
        require(launched==4 && peak>1 && peak<=4, "running task expands after permits return, within capacity");
        for (auto v:visits) require(v==1, "no dropped or duplicate tasks");
        require(pool.available()==3, "all helper permits returned");
        bool caught=false;
        try {
            scrna::parallelFor(40, 12, [&](size_t task,size_t) {
                if (task==3) throw std::runtime_error("deliberate worker failure");
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            });
        } catch (const std::runtime_error&) { caught=true; }
        require(caught && pool.available()==3, "failure joins helpers and returns every permit");
    }
    require(pool.available()==4 && !scrna::currentThreadPermitPool(), "coordinator releases its base permit and context");
    // Exact results for 1, 2 and 7 workers and under a permit pool, with every permit returned
    std::vector<double> ambient(60);
    for (size_t g=0;g<ambient.size();++g) ambient[g]=1.0/(g+2.0);
    double mass=0;
    for (double p:ambient) mass+=p;
    for (double& p:ambient) p/=mass;
    std::vector<scrna::AmbientCandidate> candidates;
    std::mt19937 cells(5);
    std::discrete_distribution<size_t> draw(ambient.begin(), ambient.end());
    for (uint32_t total : {40u,40u,90u,150u,150u,300u,301u,500u}) {
        std::vector<unsigned> counts(ambient.size(),0);
        double statistic=0;
        for (uint32_t m=0;m<total;++m) {
            const size_t g=draw(cells);
            statistic+=std::log(ambient[g]);
            statistic-=std::log((double)++counts[g]);
        }
        candidates.push_back({total,statistic});
    }
    const uint32_t simulations=1000;
    for (uint64_t seed : {1u,9137u}) {
        const auto expected=scrna::countSimulationsAtOrBelow(candidates,ambient,simulations,seed,1);
        size_t intermediate=0;
        for (auto v:expected) intermediate+=v>0 && v<simulations;
        require(intermediate>=4, "fixture has counts strictly between none and all simulations");
        for (uint32_t threads : {2u,7u})
            require(scrna::countSimulationsAtOrBelow(candidates,ambient,simulations,seed,threads)==expected,
                    "results do not depend on the number of workers");
        {
            scrna::ThreadPermit base(pool);
            scrna::ScopedThreadPermits context(&pool);
            for (uint32_t threads : {1u,2u,7u}) {
                require(scrna::countSimulationsAtOrBelow(candidates,ambient,simulations,seed,threads)==expected,
                        "results do not change under a permit pool");
                require(pool.available()==3, "simulation returns its borrowed permits");
            }
        }
        require(pool.available()==4, "every permit returned");
    }
    require(pool.peakUsed()<=4 && pool.available()==4, "shared budget never exceeded or leaked");
    std::cout << "PASS: live permit borrowing, bounded concurrency, exception cleanup and exact simulation parity\n";
}
