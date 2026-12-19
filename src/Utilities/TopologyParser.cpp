/*
 * TopologyParser.cpp
 *
 *  Created on: Mar 1, 2023
 *      Author: lorenzo
 */

#include "TopologyParser.h"

#include "../Particles/BaseParticle.h"
#include "Utils.h"

#include <fstream>

TopologyParser::TopologyParser(std::string filename) :
				_filename(filename) {
	std::ifstream topology(_filename, std::ios::in);

	if(!topology.good()) {
		throw oxDNAException("Can't read topology file '%s'. Aborting", _filename.c_str());
	}

	std::string line;
	std::getline(topology, line);

	auto split = Utils::split(line, ' ');
	if(split.size() == 2) {
		_N = std::atoi(split[0].c_str());
		_N_strands = std::atoi(split[1].c_str());
		_is_new_topology = false;
	}
	else if(split.size() >= 3 && split.back() == "5->3") {
		_N = std::atoi(split[0].c_str());
		_N_strands = std::atoi(split[1].c_str());
		_is_new_topology = true;
		// some systems (e.g. nucleic acids + proteins) store additional integers in the header
		for(uint i = 2; i < split.size() - 1; i++) {
			char *end;
			long value = std::strtol(split[i].c_str(), &end, 10);
			if(split[i].empty() || *end != '\0') {
				throw oxDNAException("The first line of a new-style topology file should contain two integers, optionally followed by more integers, "
						"and a \"5->3\" token, but '%s' is not an integer", split[i].c_str());
			}
			_header_extras.push_back((int) value);
		}
	}
	else {
		throw oxDNAException("The first line of the topology file should contain two integers and a \"5->3\" token "
				"for new-style topology or two integers for old-style topology");
	}
	topology.close();
}

TopologyParser::~TopologyParser() {

}

bool TopologyParser::is_new_topology() {
	return _is_new_topology;
}

int TopologyParser::parse_old_topology(std::vector<BaseParticle *> &particles) {
	std::ifstream topology(_filename, std::ios::in);
	std::string line;
	std::getline(topology, line);

	int N_particles = particles.size();
	int strand, i = 0;
	while(topology.good()) {
		std::getline(topology, line);
		if(line.size() == 0 || line[0] == '#') {
			continue;
		}
		if(i == N()) {
			throw oxDNAException("Too many particles found in the topology file (should be %d), aborting", N());
		}

		int tmpn3, tmpn5;
		// the base field cannot be longer than the line itself
		std::vector<char> base_buffer(line.size() + 1);
		char *base = base_buffer.data();
		int res = sscanf(line.c_str(), "%d %s %d %d", &strand, base, &tmpn3, &tmpn5);

		if(res < 4) {
			throw oxDNAException("Line %d of the topology file has an invalid syntax", i + 2);
		}

		if(tmpn3 >= N_particles || tmpn5 >= N_particles) {
			throw oxDNAException("Line %d of the topology file: the neighbour indexes (%d and %d) should be smaller than the number of particles (%d)", i + 2, tmpn3, tmpn5, N_particles);
		}

		BaseParticle *p = particles[i];

		if(tmpn3 < 0) {
			p->n3 = P_VIRTUAL;
		}
		else {
			p->n3 = particles[tmpn3];
		}
		if(tmpn5 < 0) {
			p->n5 = P_VIRTUAL;
		}
		else {
			p->n5 = particles[tmpn5];
		}

		// store the strand id
		// for a design inconsistency, in the topology file
		// strand ids start from 1, not from 0
		p->strand_id = strand - 1;

		// the base can be either a char or an integer
		if(strlen(base) == 1) {
			p->type = Utils::decode_base(base[0]);
			p->btype = Utils::decode_base(base[0]);
		}
		else {
			int i_base;
			try {
				i_base = Utils::string_to_int(base);
			}
			catch(oxDNAException &e) {
				throw oxDNAException("Particle #%d in strand #%d contains a non valid base '%s'. Aborting", i, strand, base);
			}
			if(i_base > 0) {
				p->type = i_base % 4;
			}
			else {
				p->type = 3 - ((3 - i_base) % 4);
			}
			p->btype = i_base;
		}

		if(p->type == P_INVALID) {
			throw oxDNAException("Particle #%d in strand #%d contains a non valid base '%s'. Aborting", i, strand, base);
		}
		p->index = i;
		i++;

		// here we fill the affected vector
		if(p->n3 != P_VIRTUAL) {
			p->affected.push_back(ParticlePair(p->n3, p));
		}

		if(p->n5 != P_VIRTUAL) {
			p->affected.push_back(ParticlePair(p, p->n5));
		}
	}

	topology.close();

	check_topology(particles);

	return i;
}

void TopologyParser::parse_new_topology() {
	std::ifstream topology(_filename, std::ios::in);
	std::string line;
	std::getline(topology, line);

	for(int ns = 0; ns < _N_strands; ns++) {
		// a last line that is not terminated by a newline sets eofbit but is still read correctly
		if(!std::getline(topology, line)) {
			throw oxDNAException("Not enough lines found in the topology file: %d instead of %d", ns, _N_strands);
		}

		auto split = Utils::split(line, ' ');
		if(split.empty()) {
			throw oxDNAException("Line %d of the topology file is empty, but the sequence of strand %d was expected", ns + 2, ns);
		}

		std::string input_source = "specs=" + split[0] + "\n";
		for(uint i = 1; i < split.size(); i++) {
			input_source += split[i] + "\n";
		}
		input_file seq_input;
		seq_input.init_from_string(input_source);
		_lines.push_back(seq_input);
	}

	topology.close();
}

void TopologyParser::check_topology(std::vector<BaseParticle *> &particles) {
	for(auto p : particles) {
		if(p->n3 != P_VIRTUAL) {
			if(p->n3->n5 != p) {
				throw oxDNAException("Topology inconsistency detected: particle %d's n3 points to particle %d, but that particle's n5 does not point back", p->index, p->n3->index);
			}
		}
		if(p->n5 != P_VIRTUAL) {
			if(p->n5->n3 != p) {
				throw oxDNAException("Topology inconsistency detected: particle %d's n5 points to particle %d, but that particle's n3 does not point back", p->index, p->n5->index);
			}
		}
	}
}