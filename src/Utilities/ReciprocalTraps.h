#ifndef RECIPROCALTRAPS_H_
#define RECIPROCALTRAPS_H_

#include "../Forces/MutualTrap.h"
#include "../Particles/BaseParticle.h"
#include "../Boxes/BaseBox.h"

#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <typeinfo>
#include <unordered_set>

namespace ReciprocalTraps {
using Matches = std::unordered_set<BaseForce *>;

// Match only static, identical, opposite MutualTrap entries. The CPU backend
// also requests the unmatched opposite pairs for its warning.
inline Matches identify(const std::vector<BaseParticle *> &particles, std::set<std::pair<int, int>> *unmatched = nullptr) {
	// Include the direction in the key. Each reverse entry consumes a single
	// pending entry, so duplicate springs retain their multiplicity.
	using TrapKey = std::tuple<int, int, number, number, bool>;
	std::map<TrapKey, std::vector<MutualTrap *>> pending;
	Matches matches;
	for(auto *p : particles) {
		for(auto *force : p->ext_forces) {
			if(typeid(*force) != typeid(MutualTrap)) continue;
			auto *trap = static_cast<MutualTrap *>(force);
			int a = p->index, b = trap->_p_ptr->index;
			if(a == b || trap->_rate != 0 || trap->_stiff_rate != 0) continue;
			auto reverse = pending.find({b, a, trap->_r0, trap->_stiff, trap->PBC});
			if(reverse == pending.end()) {
				pending[{a, b, trap->_r0, trap->_stiff, trap->PBC}].push_back(trap);
			}
			else {
				matches.insert(trap);
				matches.insert(reverse->second.back());
				reverse->second.pop_back();
				if(reverse->second.empty()) pending.erase(reverse);
			}
		}
	}

	// Opposite entries left unmatched differ in r0, stiff or PBC.
	if(!unmatched) return matches;
	for(auto &entry : pending) {
		int a = std::get<0>(entry.first), b = std::get<1>(entry.first);
		if(a > b) continue;
		number lowest = std::numeric_limits<number>::lowest();
		auto reverse = pending.lower_bound(TrapKey(b, a, lowest, lowest, false));
		if(reverse != pending.end() && std::get<0>(reverse->first) == b && std::get<1>(reverse->first) == a) unmatched->insert({a, b});
	}
	return matches;
}

// Keep the full directed cache for other consumers. Count only one copy
// when both spring endpoints are in the set whose energy is requested.
inline number energy(BaseParticle *p, llint step, BaseBox *box, const Matches &matches, bool cluster_only) {
	if(p->ext_forces.empty()) return 0.;
	auto pos = box->get_abs_pos(p);
	p->ext_potential = 0.;
	number total = 0.;
	for(auto *force : p->ext_forces) {
		force->set_current_particle(p);
		number value = force->potential(step, pos);
		p->ext_potential += value;
		if(matches.count(force)) {
			auto *partner = static_cast<MutualTrap *>(force)->_p_ptr;
			if(p->index > partner->index && (!cluster_only || partner->inclust)) continue;
		}
		total += value;
	}
	return total;
}

} // namespace ReciprocalTraps

#endif
