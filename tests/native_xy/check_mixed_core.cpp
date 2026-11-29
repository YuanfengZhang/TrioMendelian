// Independent mixed replay core counterexamples; not a VBT CLI acceptance test.
#include "CMixedPloidyReplay.h"
#include <cassert>
#include <iostream>
using core::SMixedVariant;
int main() {
    const std::string ref(40, 'A');
    auto v = [](int id, int sample, int pos, std::vector<std::string> alleles,
                std::vector<int> gt, std::string ps = "") {
        return SMixedVariant{id, sample, pos, alleles, gt, ps};
    };
    auto r = core::ReplayMixed(ref, 0, 40, {2,1,2}, {
        v(0,0,10,{"AA","CG"},{0,1}),
        v(1,1,10,{"A","C"},{1}),v(2,1,11,{"A","G"},{1}),
        v(3,2,10,{"A","C"},{0,1},"p"),v(4,2,11,{"A","G"},{0,1},"p")});
    assert(r.excluded.empty());
    r = core::ReplayMixed(ref, 0, 40, {2,1,2}, {
        v(0,0,10,{"AA","CG"},{1,1}),
        v(1,1,10,{"A","C"},{1}),v(2,1,11,{"A","G"},{1}),
        v(3,2,10,{"A","C"},{0,1},"p"),v(4,2,11,{"A","G"},{0,1},"p")});
    assert(!r.excluded.empty());
    r = core::ReplayMixed(ref, 0, 40, {2,1,2}, {
        v(0,0,10,{"A","C"},{1,1}),v(1,0,11,{"A","G"},{0,0}),
        v(2,1,10,{"A","C"},{0}),v(3,1,11,{"A","G"},{1}),
        v(4,2,10,{"A","C"},{0,1},"p"),v(5,2,11,{"A","G"},{0,1},"p")});
    assert(!r.excluded.empty());
    r = core::ReplayMixed(ref, 0, 40, {2,1,2}, {
        v(0,0,10,{"A","C"},{1,1}),v(1,0,11,{"A","G"},{0,0}),
        v(2,1,10,{"A","C"},{0}),v(3,1,11,{"A","G"},{1}),
        v(4,2,10,{"A","C"},{1,0},"p"),v(5,2,11,{"A","G"},{0,1},"p")});
    assert(r.excluded.empty());
    r = core::ReplayMixed(ref, 0, 40, {0,1,1}, {
        v(0,1,10,{"A","AA"},{1}),v(1,2,15,{"A","AA"},{1})});
    assert(r.excluded.empty());
    bool rejected = false;
    try { core::ReplayMixed(ref,0,11,{2,0,1},{v(0,2,10,{"AA","A"},{1})}); }
    catch (const std::exception&) { rejected = true; }
    assert(rejected);
    std::cout << "six independent replay core scenarios passed\n";
}
