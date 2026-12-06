#!/usr/bin/env python3
"""
nestedIn13.py - HGT detection from phylogenetic trees (Python port of nestedIn13.jar)

Detects horizontal gene transfer events by analyzing newick tree files for
monophyletic relationships between query and donor taxa.

Usage:
    python nestedIn13.py -dir <tree_directory> -don <donor> -dbpath <database_path> [options]
"""

import argparse
import os
import sys
import re
from collections import defaultdict, deque
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, List, Dict, Set, Tuple, Optional

VERSION = "nestedIn13.py (v1.0 - Python port)"

# =============================================================================
# Helpers extracted from inferHGT (top-of-file) — the inlined module needs them
# =============================================================================

_KNOWN_STEM_SUFFIXES = ('_dir', '_thin', '_middle', '_fat')

def hgt_stem(dirpath):
    """Stem for HGT_<stem>.info.txt / HGT_<stem>.info.annotation.txt.

    Single source of truth for HGT intermediate-file naming. Read and write
    sides MUST both call this so the names always agree (the old code had two
    different strip rules — rfind('_') on the write side vs _dir-only on the
    read side — which produced HGT_workdir.info.txt vs HGT_workdir_thin.info.txt
    and made run_hgt_filter silently read nothing).

    Examples: workdir_thin -> workdir ;  Phaeodactylum_dir -> Phaeodactylum ;
              E_coli_dir -> E_coli (only '_dir' stripped, '_coli' kept).
    """
    base = os.path.basename(dirpath.rstrip('/'))
    for suf in _KNOWN_STEM_SUFFIXES:
        if base.endswith(suf):
            return base[:-len(suf)]
    return base

def _rdbase(dbpath):
    """routinedatabase/ hierarchy: dependencies are collected under db/routinedatabase/ (new structure); old databases fall back to the db top level."""
    rd = os.path.join(dbpath, 'routinedatabase')
    return rd if os.path.isdir(rd) else dbpath

DEBUG_VERBOSE = False

def _log(msg: str):
    print(msg, flush=True)

def _debug(msg: str):
    if DEBUG_VERBOSE:
        _log(msg)

def _tree_query_from_basename(basename: str) -> str:
    query = None
    for marker in ['_2refseq', '.contre', '.tre', '.']:
        idx = basename.find(marker)
        if idx > 0:
            query = basename[:idx]
            break
    return query or ""



# =============================================================================
# Graph and Tree Parsing
# =============================================================================

class Graph:
    """Graph representation of a phylogenetic tree for bipartition analysis."""
    
    def __init__(self, edges: List[str]):
        self.graph: Dict[str, Set[str]] = defaultdict(set)
        self.edges = edges
        self._build_graph(edges)
    
    def _build_graph(self, edges: List[str]):
        for edge in edges:
            nodes = edge.split('\t')
            if len(nodes) >= 2:
                self.graph[nodes[0]].add(nodes[1])
                self.graph[nodes[1]].add(nodes[0])
    
    def _remove_node(self, node: str) -> Dict[str, Set[str]]:
        """Remove a node and return new graph without it."""
        new_graph = {k: set(v) for k, v in self.graph.items()}
        if node not in new_graph:
            return new_graph
        neighbors = new_graph[node]
        del new_graph[node]
        for n in neighbors:
            if n in new_graph:
                new_graph[n].discard(node)
        return new_graph
    
    def _bfs(self, graph: Dict[str, Set[str]], seed: str) -> Set[str]:
        """BFS from seed to find all connected nodes."""
        done = {seed}
        queue = deque([seed])
        while queue:
            current = queue.popleft()
            for neighbor in graph.get(current, set()):
                if neighbor not in done:
                    done.add(neighbor)
                    queue.append(neighbor)
        return done
    
    def get_bipartitions(self, nsupports: Dict[str, str], seed: str = None) -> List[str]:
        """Generate all bipartitions by removing each internal node."""
        nodes = sorted(self.graph.keys())  # Sort for deterministic order
        interior_nodes = [n for n in nodes if 'node_' in n]
        leaf_nodes = [n for n in nodes if 'node_' not in n]
        
        if not leaf_nodes:
            return []
        
        if seed is None:
            seed = leaf_nodes[0]
        
        bipartitions = []
        for inode in interior_nodes:
            local_graph = self._remove_node(inode)
            connected = self._bfs(local_graph, seed)
            
            side1 = {n for n in connected if n in leaf_nodes}
            side2 = set(leaf_nodes) - side1
            
            support = nsupports.get(inode, "-1")
            # Sort sets for deterministic output
            side1_str = '{' + ', '.join(sorted(side1)) + '}'
            side2_str = '{' + ', '.join(sorted(side2)) + '}'
            bipartitions.append(f"{inode}\t{support}\t{side1_str}\t{side2_str}")
        
        return bipartitions


def parse_newick(newick_str: str) -> Tuple[List[str], Dict[str, str], Dict[str, str], Dict[str, float]]:
    """
    Parse newick tree string into edges, node supports, node marks, and branch lengths.
    
    Returns:
        edges: list of "nodeA\tnodeB" strings
        nsupports: {node_name: support_value}
        node_mark: {node_name: mark_string} (for branch length calculation)
        node_branch: {node_name: branch_length} (branch lengths for each node)
    """
    newick_str = newick_str.strip()
    if not newick_str:
        return [], {}, {}
    
    edges = []
    nsupports = {}
    node_mark = {}
    node_branch = {}  # {mark: branch_length}
    
    working = newick_str
    node_tag = 0
    
    # Iteratively collapse bifurcations from innermost parentheses
    while ')' in working and node_tag < 10000:
        # Find innermost ()
        right = working.find(')')
        left = working.rfind('(', 0, right)
        if left == -1:
            break
        
        bifurcation = working[left:right + 1]
        
        # Find the extent of this bifurcation (including support value and branch length)
        # Look for support value after )
        after_close = working[right + 1:]
        # Support value (could be number before :)
        support_match = re.match(r'^([^:,(]*)[:]', after_close)
        
        if support_match:
            support = support_match.group(1).strip() if support_match.group(1) else "0"
            colon_pos = right + 1 + support_match.end(1)
            # Find branch length
            rest = working[colon_pos + 1:]
            # Branch length goes until next , or ) or end
            branch_match = re.match(r'^([^,)]*)', rest)
            branch_len = branch_match.group(1) if branch_match else "0.0"
            
            end_pos = colon_pos + 1 + len(branch_len)
        else:
            support = "0"
            branch_len = "0.0"
            end_pos = right + 1
        
        # Parse the bifurcation content
        inner = working[left + 1:right]
        parts = split_top_level(inner, ',')
        
        if len(parts) < 2:
            break
        
        node_name = f"node_{node_tag}"
        nsupports[node_name] = support
        
        # Create mark for this node - hierarchical path from root
        # Each level adds a 2-digit index
        if node_tag == 0:
            parent_mark = ""
        else:
            # Find parent mark from the working string
            parent_match = re.search(r'node_(\d+):', working[:left])
            if parent_match:
                parent_idx = int(parent_match.group(1))
                parent_mark = node_mark.get(f"node_{parent_idx}", "")
            else:
                parent_mark = ""
        
        mark = parent_mark + f"{node_tag:02d}"
        node_mark[node_name] = mark
        node_branch[mark] = float(branch_len) if branch_len else 0.0
        
        # Parse children and create edges
        child_idx = 1
        for part in parts:
            part = part.strip()
            if not part:
                continue
            
            # Check if child is a leaf or internal node
            child_match = re.match(r'^(.+?):([0-9eE.+-]+)$', part)
            if child_match:
                child_name = child_match.group(1).strip()
                child_branch = child_match.group(2)
                
                edges.append(f"{node_name}\t{child_name}")
                
                # Store child's mark and branch
                child_mark = mark + f"{child_idx:02d}"
                node_mark[child_name] = child_mark
                node_branch[child_mark] = float(child_branch)
                child_idx += 1
        
        # Replace this bifurcation with the new node in the tree string
        before = working[:left]
        after = working[end_pos:]
        working = f"{before}{node_name}:{branch_len}{after}"
        
        node_tag += 1
    
    return edges, nsupports, node_mark, node_branch


def split_top_level(s: str, delimiter: str) -> List[str]:
    """Split string by delimiter, respecting parentheses nesting."""
    parts = []
    depth = 0
    current = []
    
    for char in s:
        if char == '(':
            depth += 1
            current.append(char)
        elif char == ')':
            depth -= 1
            current.append(char)
        elif char == delimiter and depth == 0:
            parts.append(''.join(current))
            current = []
        else:
            current.append(char)
    
    if current:
        parts.append(''.join(current))
    
    return parts


# =============================================================================
# Bipartition Analysis
# =============================================================================

class ABipartition:
    """Represents a single bipartition with classification of sequences."""
    
    def __init__(self, bipartition_str: str, all_leaves: List[str] = None):
        self.bipartition = bipartition_str
        self.ingroup = ""
        self.outgroup = ""
        self.nb_donor = 0
        self.donor_seqs = []
        self.optional_seqs = []
        self.irrelevant = []
        self.all_leaves = all_leaves if all_leaves else []
        self.status = 0  # 1=monophyletic, -1=adjustable, 0=non-monophyletic, -3=no donor
    
    def check_ingroup(self, query: str, donor: str, optionals: str = "", ignored: str = ""):
        """Classify sequences in this bipartition."""
        self.nb_donor = 0
        self._set_ingroup_outgroup(query)
        
        if not self.ingroup:
            return
        
        # Parse ingroup leaves
        leaves = [l.strip() for l in self.ingroup.split(', ') if l.strip()]
        
        donor_list = [d.strip() for d in donor.split(',') if d.strip()]
        optional_list = [o.strip() for o in optionals.split(',') if o.strip()] if optionals else []
        ignored_list = [i.strip() for i in ignored.split(',') if i.strip()] if ignored else []
        
        for leaf in leaves:
            if leaf == query:
                continue
            
            # Check if donor (any donor keyword matches)
            is_donor = any(d in leaf for d in donor_list)
            if is_donor:
                self.nb_donor += 1
                self.donor_seqs.append(leaf)
                continue
            
            # Check if optional
            if optional_list:
                is_optional = any(o in leaf for o in optional_list)
                if is_optional:
                    self.optional_seqs.append(leaf)
                    continue
            
            # Check if ignored
            if ignored_list:
                is_ignored = any(i in leaf for i in ignored_list)
                if is_ignored:
                    continue
            
            self.irrelevant.append(leaf)
    
    def _set_ingroup_outgroup(self, query: str):
        """Determine which partition is ingroup (contains query) and which is outgroup."""
        # Parse bipartition: "node_X\tsupport\t{set1}\t{set2}"
        parts = self.bipartition.split('\t')
        if len(parts) < 4:
            return
        
        set1_str = parts[2].strip('{}')
        set2_str = parts[3].strip('{}')
        
        # Split by ', ' (separator used by get_bipartitions: ', '.join(sorted(set)))
        # Elements have NO quotes, so split by ', ' directly
        def parse_set(s: str) -> List[str]:
            if not s:
                return []
            elements = [elem.strip().strip("'\"") for elem in s.split(', ')]
            return [e for e in elements if e]
        
        set1 = parse_set(set1_str)
        set2 = parse_set(set2_str)
        
        self.all_leaves.extend(set1)
        self.all_leaves.extend(set2)
        
        if query in set1:
            self.ingroup = ', '.join(set1)
            self.outgroup = ', '.join(set2)
        elif query in set2:
            self.ingroup = ', '.join(set2)
            self.outgroup = ', '.join(set1)
    
    def get_status(self) -> int:
        """Get monophyly status."""
        if self.nb_donor >= 1:
            if not self.irrelevant:
                return 1  # Monophyletic
            elif len(self.irrelevant) < 3:
                return -1  # Adjustable
            else:
                return 0  # Non-monophyletic
        return -3  # No donor
    
    def get_outgroup_status(self, cutoff: int) -> int:
        """Check if outgroup meets minimum size requirement."""
        if not self.outgroup:
            return -100
        leaves = [l.strip() for l in self.outgroup.split(',') if l.strip()]
        return 0 if len(leaves) >= cutoff else -100


# =============================================================================
# Taxonomy and Time Calculation
# =============================================================================

class TaxonomyDB:
    """Taxonomy database for time calculation."""
    
    def __init__(self):
        self.tax_id_parent: Dict[str, str] = {}
        self.id_time: Dict[str, str] = {}
        self.id_name: Dict[str, str] = {}
        self.id_rank: Dict[str, str] = {}
        self.keynodes: List[str] = []
        self.abbreviation_name: Dict[str, str] = {}
        self.name_abbreviation: Dict[str, str] = {}
    
    def load_nodes(self, filepath: str):
        """Load nodes.dmp file."""
        with open(filepath, 'r') as f:
            for line in f:
                parts = [p.strip() for p in line.split('|')]
                if len(parts) >= 3:
                    tax_id = parts[0]
                    parent_id = parts[1]
                    rank = parts[2]
                    self.tax_id_parent[tax_id] = parent_id
                    self.id_rank[tax_id] = rank
                    if rank in ('phylum', 'kingdom', 'superkingdom'):
                        self.keynodes.append(tax_id)
        
        # Add hardcoded keynodes
        for kn in ['33630', '543769', '33634', '3027', '2830', '38254', '33090', '2763', '33154']:
            if kn not in self.keynodes:
                self.keynodes.append(kn)
    
    def load_merged(self, filepath: str):
        """Load merged.dmp file."""
        with open(filepath, 'r') as f:
            for line in f:
                parts = [p.strip() for p in line.split('|')]
                if len(parts) >= 3:
                    self.tax_id_parent[parts[0]] = parts[1]
                    self.id_rank[parts[0]] = 'merged'
                    self.id_name[parts[0]] = 'merged'
    
    def load_timeline(self, filepath: str):
        """Load TimeLine.txt file."""
        with open(filepath, 'r') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    self.id_time[parts[2].strip()] = parts[3].strip()
    
    def load_names(self, filepath: str):
        """Load names.dmp file."""
        with open(filepath, 'r') as f:
            for line in f:
                parts = [p.strip() for p in line.split('|')]
                if len(parts) >= 4 and 'scientific name' in parts[3]:
                    self.id_name[parts[0]] = parts[1]
    
    def load_sequence_ids(self, db_seq_file: str, query_seq_file: str):
        """Load sequence ID mapping files."""
        # Load Database_sequences_id.txt
        if os.path.exists(db_seq_file):
            print(f"[DEBUG] Loading database sequence IDs from: {db_seq_file}")
            count = 0
            with open(db_seq_file, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        abbrev = parts[0].strip()  # e.g., n_13830659@@2850
                        name = parts[1].strip()     # e.g., Chromalveolate--Stramenopiles--Phatr.Phatr3_EG02218.p1xx@@2850
                        self.abbreviation_name[abbrev] = name
                        self.name_abbreviation[name] = abbrev
                        count += 1
            print(f"[DEBUG] Loaded {count} database entries")
        
        # Load Query_sequences_id.txt
        if os.path.exists(query_seq_file):
            print(f"[DEBUG] Loading query sequence IDs from: {query_seq_file}")
            count = 0
            with open(query_seq_file, 'r') as f:
                for line in f:
                    parts = line.strip().split('\t')
                    if len(parts) >= 2:
                        abbrev = parts[0].strip()  # e.g., n__37@@2850
                        name = parts[1].strip()     # e.g., Chromalveolate--Stramenopiles--Phaeodactylum_tricornutum.Phatr3_EG02218.p1@@2850
                        self.abbreviation_name[abbrev] = name
                        self.name_abbreviation[name] = abbrev
                        count += 1
            print(f"[DEBUG] Loaded {count} query entries")
        
        print(f"[DEBUG] abbreviation_name size: {len(self.abbreviation_name)}")
        print(f"[DEBUG] name_abbreviation size: {len(self.name_abbreviation)}")


def find_ancestor(taxonomy: TaxonomyDB, names: List[str]) -> List[str]:
    """Find the common ancestor path for a group of taxonomic names."""
    ancestor = []
    
    for name in names:
        # Extract taxid from name (after last @@)
        last_at = name.rfind('@@')
        if last_at == -1:
            continue
        tax_id = name[last_at + 2:]  # Skip both @@ characters
        
        # Build path to root
        path = [tax_id]
        while tax_id != '1' and tax_id in taxonomy.tax_id_parent:
            tax_id = taxonomy.tax_id_parent[tax_id]
            path.insert(0, tax_id)
        
        if not ancestor:
            ancestor = path
        else:
            # Find common prefix
            min_len = min(len(ancestor), len(path))
            for j in range(min_len):
                if ancestor[j] != path[j]:
                    ancestor = ancestor[:j]
                    break
    
    return ancestor


def calculate_time(taxonomy: TaxonomyDB, group: List[str]) -> Tuple[str, str]:
    """
    Calculate the divergence time for a group of sequences.
    
    Returns:
        (time_value, name_of_min_range)
    """
    if not group:
        return "NA", ""
    
    ancestor = find_ancestor(taxonomy, group)
    if not ancestor:
        return "NA", ""
    lca = ancestor[-1]

    def _time(tid):
        v = taxonomy.id_time.get(tid, 'NA')
        return v if v != 'NA' else None

    time_val = "NA"
    name_range = "-"

    # 1. If the minimum boundary (LCA) has a time bar, use it directly
    t_lca = _time(lca)
    if t_lca is not None:
        time_val = t_lca
        if lca in taxonomy.id_name:
            name_range = taxonomy.id_name[lca].replace(' ', '_')
    else:
        # Missing node ages remain unknown. Ancestor/descendant bounds are
        # recorded separately by lib.hgt_direction; never impute a point age.
        if lca in taxonomy.id_name:
            name_range = taxonomy.id_name[lca].replace(' ', '_')

    # Add keynode names (kingdom/phylum level names)
    keynode_names = []
    for i in range(len(ancestor) - 1, -1, -1):
        tax_id = ancestor[i]
        if tax_id in taxonomy.keynodes and tax_id in taxonomy.id_name:
            keynode_names.append(taxonomy.id_name[tax_id].replace(' ', '_'))
    
    if keynode_names:
        # Build hierarchical name: Kingdom.Phylum.Genus_species
        name_range = '.'.join(reversed(keynode_names)) + '.' + name_range
    
    return time_val, name_range


# =============================================================================
# HGT Information Calculation
# =============================================================================

class HGTInformation:
    """Calculate HGT-specific metrics."""
    
    def __init__(self, taxonomy: TaxonomyDB):
        self.taxonomy = taxonomy
        self.sequence_score: Dict[str, float] = {}
        self.sequence_evalue: Dict[str, float] = {}
        self.sequence_bl: Dict[str, float] = {}
        self.ingroup: List[str] = []
        self.outgroup: List[str] = []
        self.skip: List[str] = []
        self.all_leaves: List[str] = []
        self.query: str = ""
        self.ancestor_of_receptor: List[str] = []


class BlastCacheLoader:
    """Load and reuse BLAST-derived score/evalue maps per blast_dir."""

    def __init__(self, taxonomy: TaxonomyDB):
        self.taxonomy = taxonomy
        self._cache: Dict[str, Dict[str, Dict[str, float]]] = {}

    def get(self, blast_dir: str) -> Dict[str, Dict[str, float]]:
        if not blast_dir or not os.path.isdir(blast_dir):
            return {'score': {}, 'evalue': {}}
        if blast_dir in self._cache:
            return self._cache[blast_dir]
        info = HGTInformation(self.taxonomy)
        info.load_all_blast_scores(blast_dir)
        cache_entry = {
            'score': dict(info.sequence_score),
            'evalue': dict(info.sequence_evalue),
        }
        self._cache[blast_dir] = cache_entry
        return cache_entry
    
    def load_blast_scores(self, blast_files: List[str]):
        """Parse BLAST output files for scores and e-values."""
        for filepath in blast_files:
            if not os.path.exists(filepath):
                continue
            
            # Check if it's a .info file
            if filepath.endswith('.info'):
                self._parse_info_file(filepath)
            else:
                self._parse_blast_file(filepath)
    
    def load_all_blast_scores(self, blast_dir: str):
        """Parse all BLAST output files in the directory for scores and e-values."""
        if not os.path.isdir(blast_dir):
            return
        
        for filename in os.listdir(blast_dir):
            if filename.endswith('_2refseq_ex') or filename.endswith('_2refseq_hmm') or filename.endswith('_2refseq'):
                filepath = os.path.join(blast_dir, filename)
                self._parse_blast_file(filepath)
    
    def _parse_blast_file(self, filepath: str):
        """Parse raw BLAST output file."""
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            current_seq = ""
            debug_count = 0
            for line in f:
                line = line.strip()
                if line.startswith('>'):
                    # Extract sequence abbreviation - match Java: str.substring(1, spacing).trim()
                    # where spacing is the first space after the last '@'
                    raw = line[1:]
                    last_at = raw.rfind('@')
                    if last_at >= 0:
                        space_after_at = raw.find(' ', last_at)
                        current_seq = raw[:space_after_at].strip() if space_after_at > 0 else raw.strip()
                    else:
                        current_seq = raw.split()[0] if raw.split() else ""
                    if debug_count < 3:
                        _debug(f"[DEBUG] current_seq: {current_seq}")
                        debug_count += 1
                
                if 'Score = ' in line:
                    # Parse score - format: "Score = 236 bits (602),  Expect = 2.61e-73"
                    score_match = re.search(r'Score =\s*([0-9.]+)\s*bits', line)
                    if score_match:
                        score = float(score_match.group(1))
                        short_name = self.taxonomy.abbreviation_name.get(current_seq, current_seq)
                        self.sequence_score[short_name] = score
                        
                        # Also store using full format name (from name_abbreviation mapping)
                        # This handles the case where tree files use full names but BLAST uses short names
                        if short_name in self.taxonomy.name_abbreviation:
                            abbrev = self.taxonomy.name_abbreviation[short_name]
                            # Get the full name from abbreviation_name using the abbreviation
                            if abbrev in self.taxonomy.abbreviation_name:
                                full_name = self.taxonomy.abbreviation_name[abbrev]
                                self.sequence_score[full_name] = score
                        
                        if debug_count < 5:
                            _debug(f"[DEBUG] score: {score}, short_name: {short_name}")
                    
                    # Parse e-value - format: "Expect = 2.61e-73"
                    eval_match = re.search(r'Expect\s*=\s*([0-9.eE+-]+)', line)
                    if eval_match:
                        eval_str = eval_match.group(1)
                        try:
                            if 'e' in eval_str.lower():
                                parts = eval_str.lower().split('e')
                                base = float(parts[0]) if parts[0] else 1.0
                                exp = float(parts[1])
                                evalue = base * (10 ** exp)
                            else:
                                evalue = float(eval_str)
                            short_name = self.taxonomy.abbreviation_name.get(current_seq, current_seq)
                            self.sequence_evalue[short_name] = evalue
                            
                            # Also store using full format name (from name_abbreviation mapping)
                            # This handles the case where tree files use full names but BLAST uses short names
                            if short_name in self.taxonomy.name_abbreviation:
                                abbrev = self.taxonomy.name_abbreviation[short_name]
                                # Get the full name from abbreviation_name using the abbreviation
                                if abbrev in self.taxonomy.abbreviation_name:
                                    full_name = self.taxonomy.abbreviation_name[abbrev]
                                    self.sequence_evalue[full_name] = evalue
                            
                            if debug_count < 5:
                                _debug(f"[DEBUG] evalue: {evalue}, short_name: {short_name}")
                                debug_count += 1
                        except ValueError:
                            pass
    
    def _parse_info_file(self, filepath: str):
        """Parse .info file (pre-processed BLAST results).
        Format: seq_name\tscore\tquery_name\tquery_len\talign_len\tsubj_len\tidentity\tcov1\tcov2
        """
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                parts = line.split('\t')
                if len(parts) < 7:
                    continue
                
                seq_name = parts[0]
                try:
                    score = float(parts[1])
                    identity = float(parts[6])
                    
                    # Calculate approximate e-value from score
                    # This is a rough approximation - original uses actual e-value
                    # For now, use identity as a proxy
                    evalue = 10 ** (-identity * 2)  # Rough approximation
                    
                    # Store in maps
                    self.sequence_score[seq_name] = score
                    self.sequence_evalue[seq_name] = evalue
                except (ValueError, IndexError):
                    continue
    
    def find_ingroup(self):
        """Find sequences that share ancestry with receptor."""
        if not self.ancestor_of_receptor:
            return
        
        for name in self.all_leaves:
            last_at = name.rfind('@@')
            if last_at == -1:
                continue
            tax_id = name[last_at + 2:]  # Skip both @@ characters
            
            # Build path to root
            path = [tax_id]
            while tax_id != '1' and tax_id in self.taxonomy.tax_id_parent:
                tax_id = self.taxonomy.tax_id_parent[tax_id]
                path.insert(0, tax_id)
            
            # Check if shares ancestry with receptor
            shares = True
            for j in range(min(len(path), len(self.ancestor_of_receptor) - 1)):
                if path[j] != self.ancestor_of_receptor[j]:
                    shares = False
                    break
            
            # Exclude skip and query
            if name in self.skip:
                shares = False
            if name == self.query:
                shares = False
            
            if shares:
                self.ingroup.append(name)
    
    def _find_min_evalue(self, group: List[str]) -> Tuple[str, float]:
        if not group:
            return "NA", 1.0
        min_eval = float('inf')
        min_name = ""
        for name in group:
            # First try direct lookup
            eval_val = self.sequence_evalue.get(name, None)
            
            # If not found, try to match by taxid and gene_id
            if eval_val is None and '@@' in name:
                # Extract taxid and gene_id from name
                gene_part, taxid = name.rsplit('@@', 1)
                if '.' in gene_part:
                    gene_id = gene_part.split('.')[-1]  # e.g., Phatr3_EG00193.p1
                    # Search for matching key in sequence_evalue
                    for key in self.sequence_evalue.keys():
                        if '@@' in key:
                            key_gene_part, key_taxid = key.rsplit('@@', 1)
                            if key_taxid == taxid:
                                # Check if gene_id matches (with or without xx suffix)
                                key_gene_id = key_gene_part.split('.')[-1] if '.' in key_gene_part else ''
                                if gene_id == key_gene_id or gene_id + 'xx' == key_gene_id:
                                    eval_val = self.sequence_evalue[key]
                                    break
            
            if eval_val is None:
                eval_val = float('inf')
            
            if eval_val < min_eval:
                min_eval = eval_val
                min_name = name
        
        # Debug: check if any group member is in sequence_evalue
        if DEBUG_VERBOSE and min_eval == float('inf') and group:
            _debug(f"[DEBUG] No evalue found for any of {len(group)} group members")
            _debug(f"[DEBUG] First member: {group[0]}")
            _debug(f"[DEBUG] sequence_evalue size: {len(self.sequence_evalue)}")
            if 'EG02218' in group[0]:
                _debug(f"[DEBUG] EG02218 found in group")
                for key in list(self.sequence_evalue.keys())[:10]:
                    if 'EG02218' in key or 'Phatr3_' in key:
                        _debug(f"[DEBUG] Matching key: {key}")
        
        return min_name, min_eval
    
    def _find_max_score(self, group: List[str]) -> Tuple[str, float]:
        if not group:
            return "NA", 0.0
        max_score = float('-inf')
        max_name = ""
        for name in group:
            # First try direct lookup
            score = self.sequence_score.get(name, None)
            
            # If not found, try to match by taxid and gene_id
            if score is None and '@@' in name:
                # Extract taxid and gene_id from name
                gene_part, taxid = name.rsplit('@@', 1)
                if '.' in gene_part:
                    gene_id = gene_part.split('.')[-1]  # e.g., Phatr3_EG00193.p1
                    # Search for matching key in sequence_score
                    for key in self.sequence_score.keys():
                        if '@@' in key:
                            key_gene_part, key_taxid = key.rsplit('@@', 1)
                            if key_taxid == taxid:
                                # Check if gene_id matches (with or without xx suffix)
                                key_gene_id = key_gene_part.split('.')[-1] if '.' in key_gene_part else ''
                                if gene_id == key_gene_id or gene_id + 'xx' == key_gene_id:
                                    score = self.sequence_score[key]
                                    break
            
            if score is None:
                score = float('-inf')
            
            if score > max_score:
                max_score = score
                max_name = name
        return max_name, max_score
    
    def _find_min_bl(self, group: List[str]) -> Tuple[str, float]:
        if not group:
            return "NA", 100.0
        min_bl = float('inf')
        min_name = ""
        for name in group:
            bl = self.sequence_bl.get(name, float('inf'))
            if bl < min_bl:
                min_bl = bl
                min_name = name
        return min_name, min_bl
    
    def _calculate_ch(self, outgroup: List[str], in_value: float, flag: int, 
                      data: Dict[str, float]) -> float:
        """Calculate confidence score."""
        if not outgroup:
            return 1.0
        
        count_less = 0
        count_greater = 0
        for name in outgroup:
            val = data.get(name, 0)
            if val < in_value:
                count_less += 1
            elif val > in_value:
                count_greater += 1
        
        if flag == 1:
            return count_less / len(outgroup)
        else:
            return count_greater / len(outgroup)
    
    def calculate(self) -> str:
        """Calculate all HGT information metrics."""
        debug_eg = False
        if DEBUG_VERBOSE:
            if self.ingroup:
                for name in self.ingroup:
                    if 'EG02218' in name:
                        debug_eg = True
                        break
            if not debug_eg and self.outgroup:
                for name in self.outgroup:
                    if 'EG02218' in name:
                        debug_eg = True
                        break
            if not debug_eg and self.query and 'EG02218' in self.query:
                debug_eg = True
        
        if debug_eg:
            _debug(f"[DEBUG] EG02218 calculate - query: {self.query}")
            _debug(f"[DEBUG] EG02218 calculate - ingroup size: {len(self.ingroup)}, outgroup size: {len(self.outgroup)}")
            if self.ingroup:
                _debug(f"[DEBUG] EG02218 calculate - ingroup[0]: {self.ingroup[0]}")
                _debug(f"[DEBUG] EG02218 calculate - in sequence_evalue: {self.ingroup[0] in self.sequence_evalue}")
                if self.ingroup[0] in self.sequence_evalue:
                    _debug(f"[DEBUG] EG02218 calculate - ingroup[0] evalue: {self.sequence_evalue[self.ingroup[0]]}")
            if self.outgroup:
                _debug(f"[DEBUG] EG02218 calculate - outgroup[0]: {self.outgroup[0]}")
                _debug(f"[DEBUG] EG02218 calculate - out in sequence_evalue: {self.outgroup[0] in self.sequence_evalue}")
                if self.outgroup[0] in self.sequence_evalue:
                    _debug(f"[DEBUG] EG02218 calculate - outgroup[0] evalue: {self.sequence_evalue[self.outgroup[0]]}")
        
        # AI (Asymmetry Index) based on e-values
        _, in_eval = self._find_min_evalue(self.ingroup)
        _, out_eval = self._find_min_evalue(self.outgroup)
        
        if debug_eg:
            _debug(f"[DEBUG] EG02218 calculate - in_eval: {in_eval}, out_eval: {out_eval}")
            if self.ingroup:
                _debug(f"[DEBUG] EG02218 calculate - checking ingroup[0]: {self.ingroup[0]}")
                if '@@' in self.ingroup[0]:
                    _, name_taxid = self.ingroup[0].rsplit('@@', 1)
                    _debug(f"[DEBUG] EG02218 calculate - ingroup[0] taxid: {name_taxid}")
                    _debug(f"[DEBUG] EG02218 calculate - sequence_evalue keys sample:")
                    for key in list(self.sequence_evalue.keys())[:5]:
                        if '@@' in key:
                            _, key_taxid = key.rsplit('@@', 1)
                            _debug(f"[DEBUG] EG02218 calculate - key: {key}, taxid: {key_taxid}, evalue: {self.sequence_evalue[key]}")
        
        import math
        AI = math.log10(in_eval + 1e-200) - math.log10(out_eval + 1e-200)
        AI = round(AI, 2)
        
        if AI > 0:
            CHE = self._calculate_ch(self.outgroup, in_eval, 1, self.sequence_evalue) * 100
        elif AI < 0:
            CHE = self._calculate_ch(self.outgroup, in_eval, 2, self.sequence_evalue) * 100
        else:
            CHE = 0.0
        CHE = round(CHE, 2)
        
        # hU (score difference)
        _, in_score = self._find_max_score(self.ingroup)
        _, out_score = self._find_max_score(self.outgroup)
        hU = round(out_score - in_score, 2)
        
        if hU > 0:
            CHS = self._calculate_ch(self.outgroup, in_score, 2, self.sequence_score) * 100
        elif hU < 0:
            CHS = self._calculate_ch(self.outgroup, in_score, 1, self.sequence_score) * 100
        else:
            CHS = 0.0
        CHS = round(CHS, 2)
        
        # hBL (branch length difference)
        _, in_bl = self._find_min_bl(self.ingroup)
        _, out_bl = self._find_min_bl(self.outgroup)
        hBL = round(in_bl - out_bl, 2)
        
        if hBL > 0:
            CHBL = self._calculate_ch(self.outgroup, in_bl, 1, self.sequence_bl) * 100
        elif hBL < 0:
            CHBL = self._calculate_ch(self.outgroup, in_bl, 2, self.sequence_bl) * 100
        else:
            CHBL = 0.0
        CHBL = round(CHBL, 2)
        
        # Find representative (min e-value in outgroup)
        ms_name, _ = self._find_min_evalue(self.outgroup)
        
        # Find representatives in skip
        rep_list = []
        skip_copy = list(self.skip)
        for _ in range(len(self.skip) - 1):
            if not skip_copy:
                break
            name, _ = self._find_min_evalue(skip_copy)
            rep_list.append(name)
            if name in skip_copy:
                skip_copy.remove(name)
        if skip_copy:
            name, _ = self._find_min_evalue(skip_copy)
            rep_list.append(name)
        
        representative = ','.join(rep_list)
        
        return f"{ms_name}\t{representative}\t{AI}({CHE})\t{hU}({CHS})\t{hBL}({CHBL})"


# =============================================================================
# Tree Processing
# =============================================================================

def process_tree(tree_file: str, donor: str, cutoff: float, optionals: str, 
                 ignored: str, min_strong_node: int, min_all_node: int,
                 min_outgroup_size: int, taxonomy: TaxonomyDB,
                 min_receptor: int = 2, min_donor: int = 2,
                 blast_dir: str = "", blast_cache: Optional[Dict[str, Dict[str, float]]] = None,
                 tree_bundle: Optional[Dict[str, Any]] = None) -> Tuple[str, List[str], List[str]]:
    """
    Process a single tree file for HGT detection.
    
    Returns:
        (result_line, hgt_info_lines, ingroup_sequences)
    """
    # Extract query / precomputed tree bundle
    if tree_bundle is not None:
        basename = tree_bundle['basename']
        query = tree_bundle['query']
        node_mark = tree_bundle['node_mark']
        node_branch = tree_bundle['node_branch']
        bipartitions = tree_bundle['bipartitions']
    else:
        basename = os.path.basename(tree_file)
        query = _tree_query_from_basename(basename)
        if not query:
            return "", [], []
        with open(tree_file, 'r', encoding='utf-8', errors='ignore') as f:
            tree_str = f.readline().strip()
        if not tree_str:
            return "", [], []
        edges, nsupports, node_mark, node_branch = parse_newick(tree_str)
        if not edges:
            return "", [], []
        graph = Graph(edges)
        bipartitions = graph.get_bipartitions(nsupports, seed=query)
    
    # Load BLAST data if available
    hgt_info = HGTInformation(taxonomy)
    hgt_info.query = query
    
    # Branch length helper: mirrors Java CalculateBranchLength.calculateAllToQueryBL()
    # node_mark: {seq_name -> mark_string}, node_branch: {mark_string -> branch_length}
    # calculate1(node) = sum of branch lengths from root to node (using mark hierarchy)
    # calculate(mark)  = sum of branch lengths from root to mark
    def _bl_calculate(mark: str) -> float:
        """Sum branch lengths from root down to 'mark' (Java: calculate(mark))."""
        s = 0.0
        while len(mark) > 2:
            if mark in node_branch:
                s += node_branch[mark]
            mark = mark[:-2]
        return s

    def _bl_calculate1(seq_name: str) -> float:
        """Sum branch lengths from root to seq_name (Java: calculate1(node))."""
        mark = node_mark.get(seq_name, "")
        return _bl_calculate(mark)

    def _bl_all_to_query(node_name: str, query_name: str) -> float:
        """Tree distance between node_name and query_name (Java: calculateAllToQueryBL)."""
        query_mark = node_mark.get(query_name, "")
        node_mark_str = node_mark.get(node_name, "")
        if not query_mark or not node_mark_str:
            return float('inf')
        # Find longest common prefix (in steps of 2 chars)
        repetition = ""
        number = 1
        sub_q = query_mark[:number]
        sub_n = node_mark_str[:number]
        while sub_n == sub_q:
            repetition = sub_n
            number += 2
            if len(query_mark) < number or len(node_mark_str) < number:
                break
            sub_q = query_mark[:number]
            sub_n = node_mark_str[:number]
        length_minus = _bl_calculate(repetition) if repetition else 0.0
        length0 = _bl_calculate1(query_name)
        length = _bl_calculate1(node_name)
        return length + length0 - 2.0 * length_minus
    
    if blast_cache is not None:
        hgt_info.sequence_score = dict(blast_cache.get('score', {}))
        hgt_info.sequence_evalue = dict(blast_cache.get('evalue', {}))
    elif blast_dir and os.path.isdir(blast_dir):
        hgt_info.load_all_blast_scores(blast_dir)
    
    # Process each bipartition
    # Mirrors Java AllBipartitions.visitAllBipartitions() exactly:
    #   - Donors (list): de-dup key for weak-support bipartitions; also tracks strong ones
    #   - DonorsStrong (list): de-dup key for strong-support bipartitions only
    #   - supportDonorsAndOptionals (list): accepted bipartitions sorted by count DESC
    #   - countArr (list): parallel count (donor+optional) for sorting
    #   - realDonors / realReceptors / hgt_info_temps: parallel data lists
    all_leaves = []
    Donors = []        # tracks all unique donor-sets seen (weak de-dup)
    DonorsStrong = []  # tracks unique donor-sets in strong bipartitions only
    
    support_records = []   # each entry: (record_str, count, real_donor, real_receptor, hgt_info_temp)
    # hgt_info_temp format: "query\trole\tdonor_name\tdonor_time\treceptor_name\treceptor_time"

    for bp_str in bipartitions:
        # Java: first bipartition initialises allLeaves; subsequent ones don't
        if not all_leaves:
            bp = ABipartition(bp_str, all_leaves)
            bp.check_ingroup(query, donor, optionals, ignored)
            all_leaves = bp.all_leaves[:]
        else:
            bp = ABipartition(bp_str)
            bp.check_ingroup(query, donor, optionals, ignored)

        status = bp.get_status()
        outgroup_status = bp.get_outgroup_status(0)  # Original default: minOutGroupSize=0 (no filter)
        
        # Original Java: if ((aStatus += bp.getOutgroupStatus(this.outgroupSizeCutoff)) > 0)
        if status + outgroup_status <= 0:
            continue

        # Parse support value
        parts = bp_str.split('\t')
        support_str = parts[1] if len(parts) > 1 else "-1"
        ancestor_node = parts[0] if len(parts) > 0 else ""

        is_strong = True  # flag1
        is_weak = True    # flag2

        if support_str == "-1":
            is_strong = False
            is_weak = False
        else:
            for s in support_str.split('/'):
                try:
                    s_val = float(s)
                    if s_val > 1.0:
                        if s_val < cutoff:
                            is_strong = False
                    elif s_val < cutoff / 100.0:
                        is_strong = False
                    if s_val <= 0.0:
                        is_weak = False
                except ValueError:
                    pass

        # De-dup key: sorted donor seqs joined
        sorted_donors = sorted(bp.donor_seqs)
        donor_key = ','.join(sorted_donors)

        if is_strong:
            # Java: donorPopulationInRecord() -- always add to Donors (ignore return)
            if donor_key not in Donors:
                Donors.append(donor_key)
            # Java: if donorPopulationInRecordStrong() returns True (already seen) -> continue
            if donor_key in DonorsStrong:
                continue
            DonorsStrong.append(donor_key)
        else:
            # Weak support branch (flag2)
            if not is_weak:
                continue
            # Java: if donorPopulationInRecord() returns True (already seen) -> continue
            if donor_key in Donors:
                continue
            Donors.append(donor_key)

        # --- Time calculation ---
        donor_time, donor_name = calculate_time(taxonomy, bp.donor_seqs)
        optional_with_query = bp.optional_seqs + [query] if bp.optional_seqs else []
        receptor_time, receptor_name = calculate_time(taxonomy, optional_with_query)

        # The legacy Python port only screens candidates. Direction is assigned
        # by the same global NCBI-backbone assessment as the C-backed path.
        role = 'unresolved'
        final_donor_name = final_receptor_name = 'NA'
        final_donor_time = final_receptor_time = 'NA'
        real_donor = list(bp.donor_seqs)
        real_receptor = list(bp.optional_seqs)
        min_rec1, min_don1 = min_receptor - 1, min_donor

        # Check minimum counts (Java line 260 / 357)
        if len(real_receptor) < min_rec1 or len(real_donor) < min_don1:
            continue

        hgt_info_temp = f"{query}\t{role}\t{final_donor_name}\t{final_donor_time}\t{final_receptor_name}\t{final_receptor_time}"

        # count = donor_seqs + optional_seqs (Java: bp.getDonorSeqs().size() + bp.getOptionalSeqs().size())
        count = len(bp.donor_seqs) + len(bp.optional_seqs)

        # Insert into support_records sorted by count DESC (Java lines 282-298)
        record_entry = (ancestor_node, support_str, bp.donor_seqs[:], bp.optional_seqs[:],
                        count, real_donor, real_receptor, hgt_info_temp)
        inserted = False
        for idx in range(len(support_records)):
            if support_records[idx][4] < count:
                support_records.insert(idx, record_entry)
                inserted = True
                break
        if not inserted:
            support_records.append(record_entry)

    # --- After all bipartitions: update allLeaves in hgt_info ---
    hgt_info.all_leaves = all_leaves

    # Add allToQueryBL to hgt_info (Java lines 411-416)
    # Compute tree distance from each leaf to query using the mark hierarchy
    if support_records:
        sequence_bl = {}
        for leaf in all_leaves:
            sequence_bl[leaf] = _bl_all_to_query(leaf, query)
        hgt_info.sequence_bl.update(sequence_bl)

    # --- Build HGT info lines (Java lines 418-426) ---
    hgt_info_lines = []
    for i, record_entry in enumerate(support_records):
        (ancestor_node, support_str, donor_seqs, optional_seqs,
         count, real_donor, real_receptor, hgt_info_temp) = record_entry

        hgt_info.outgroup = real_donor
        hgt_info.skip = real_receptor + [query] if real_receptor else [query]
        hgt_info.query = query
        hgt_info.all_leaves = all_leaves

        # Find ancestor of receptor
        if real_receptor:
            hgt_info.ancestor_of_receptor = find_ancestor(taxonomy, real_receptor + [query])
        else:
            hgt_info.ancestor_of_receptor = find_ancestor(taxonomy, [query])

        hgt_info.find_ingroup()
        hgt_metrics = hgt_info.calculate()

        node_level = i + 1
        info_line = f"{hgt_info_temp}\t{hgt_metrics}\t{node_level}"
        hgt_info_lines.append(info_line)

    # --- Determine fate ---
    # Java lines 428-433: remove DonorsStrong entries from Donors, then count
    for ds in DonorsStrong:
        if ds in Donors:
            Donors.remove(ds)
    total_strong = len(DonorsStrong)   # nbStrongMonophyleticNodes
    total_weak = len(Donors)           # nbWeakMonophyleticNodes

    if total_strong > min_strong_node:
        fate = 9
    elif total_strong == min_strong_node and (total_strong + total_weak) >= min_all_node:
        fate = 2
    elif total_strong == 1:
        fate = 1
    else:
        fate = 0

    if fate > 1:
        result = f"{query}\t{total_strong}\t{total_weak}\t{total_strong + total_weak}"
        return result, hgt_info_lines, all_leaves

    return "", [], []


# =============================================================================
# Main Entry Point
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description='HGT detection from phylogenetic trees',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=f"""
Examples:
  python nestedIn13.py -dir trees/ -don Bacteria -dbpath /path/to/database
  python nestedIn13.py -dir trees/ -don Bacteria,Cyanobacteria -dbpath /path/to/database -cut 70

{VERSION}
""")
    
    parser.add_argument('-v', '--version', action='version', version=VERSION)
    parser.add_argument('-dir', '--directory', required=True, help='Input directory containing newick trees')
    parser.add_argument('-don', '--donor', required=True, help='Donor(s); separate multiple donors with comma')
    parser.add_argument('-cut', '--cutoff', type=float, default=0.0, help='Node support cutoff in percent [0,100] (default 0.0)')
    parser.add_argument('-out', '--output', help='Specify suffix for output directory and files')
    parser.add_argument('-opt', '--optional', default='', help='Optional taxa allowed in monophyletic ingroup')
    parser.add_argument('-ign', '--ignore', default='', help='Taxa to be ignored while screening trees')
    parser.add_argument('-igp', '--ingroup', action='store_true', default=True, help='Export details of monophyletic ingroups')
    parser.add_argument('-ssn', '--ssnode', type=int, default=1, help='Minimal strongly supported nodes uniting query and donors (default=1)')
    parser.add_argument('-asn', '--asnode', type=int, default=1, help='Minimal number of all supporting nodes uniting query and donors (default=1)')
    parser.add_argument('-ogs', '--outgroupsize', type=int, default=0, help='Minimal outgroup size for a tree to be considered valid (default=0)')
    parser.add_argument('-thd', '--thread', type=int, default=1, help='Number of threads to use (default=1)')
    parser.add_argument('-dbpath', '--dirOfDatabase', required=True, help='Directory of database')
    parser.add_argument('-mrn', '--minimalReceptorNumber', type=int, default=0, help='Minimal number of receptor (default=0)')
    parser.add_argument('-mdn', '--minimalDonorNumber', type=int, default=0, help='Minimal number of donor (default=0)')
    parser.add_argument('--case', type=int, default=0, help='Split trees into N cases (N nodes); 0 = no split')
    parser.add_argument('--case-id', type=int, default=0, help='Process case X of --case (1..N); used with --case')
    
    args = parser.parse_args()
    
    # Validate inputs
    if not os.path.isdir(args.directory):
        print(f"Error: directory not found: {args.directory}", file=sys.stderr)
        sys.exit(1)
    
    if not os.path.isdir(args.dirOfDatabase):
        print(f"Error: database not found: {args.dirOfDatabase}", file=sys.stderr)
        sys.exit(1)
    
    # Load taxonomy database
    taxonomy = TaxonomyDB()
    
    nodes_file = os.path.join(_rdbase(args.dirOfDatabase), 'taxdump', 'nodes.dmp')
    if os.path.exists(nodes_file):
        taxonomy.load_nodes(nodes_file)
    
    merged_file = os.path.join(_rdbase(args.dirOfDatabase), 'taxdump', 'merged.dmp')
    if os.path.exists(merged_file):
        taxonomy.load_merged(merged_file)
    
    timeline_file = os.path.join(_rdbase(args.dirOfDatabase), 'TimeLine.txt')
    if os.path.exists(timeline_file):
        taxonomy.load_timeline(timeline_file)
    
    names_file = os.path.join(_rdbase(args.dirOfDatabase), 'taxdump', 'names.dmp')
    if os.path.exists(names_file):
        taxonomy.load_names(names_file)
    
    # Load sequence ID mappings
    parent_dir = os.path.dirname(args.directory)
    db_seq_file = os.path.join(parent_dir, 'Database_sequences_id.txt')
    query_seq_file = os.path.join(parent_dir, 'Query_sequences_id.txt')
    taxonomy.load_sequence_ids(db_seq_file, query_seq_file)
    
    # Set defaults for minimum counts
    min_receptor = max(args.minimalReceptorNumber, 2) if args.minimalReceptorNumber > 0 else 2
    min_donor = max(args.minimalDonorNumber, 2) if args.minimalDonorNumber > 0 else 2
    
    # Find tree files
    tree_files = []
    for f in os.listdir(args.directory):
        if f.endswith(('.tree', '.tre', '.treefile')):
            tree_files.append(os.path.join(args.directory, f))

    # --case/--case-id: process only this case's slice of trees (HGT per tree is
    # independent; the caller merges each case's HGT_final_info afterwards)
    if args.case and args.case_id:
        n = len(tree_files)
        size = n // args.case + (1 if n % args.case else 0)
        chunks = [tree_files[i:i + size] for i in range(0, n, size)]
        while len(chunks) < args.case:
            chunks.append([])
        if args.case_id < 1 or args.case_id > args.case:
            print("Error: --case-id %d out of range 1..%d" % (args.case_id, args.case), file=sys.stderr)
            sys.exit(1)
        tree_files = chunks[args.case_id - 1]
        print("Case %d/%d: %d of %d trees" % (args.case_id, args.case, len(tree_files), n))
    elif args.case and not args.case_id:
        print("Error: --case given without --case-id", file=sys.stderr)
        sys.exit(1)

    if not tree_files:
        print("No tree files found.", file=sys.stderr)
        sys.exit(1)
    
    print(f"Directory: {args.directory}")
    print(f"Donor(s): {args.donor}")
    print(f"Branch support cutoff: {args.cutoff}")
    if args.optional:
        print(f"Optional taxa: {args.optional}")
    if args.ignore:
        print(f"Ignored taxa: {args.ignore}")
    if args.ssnode > 1:
        print(f"Strong node number cutoff: {args.ssnode}")
    if args.asnode > 2:
        print(f"All node number cutoff: {args.asnode}")
    if args.outgroupsize > 0:
        print(f"Outgroup size cutoff: {args.outgroupsize}")
    
    # Setup output - in parent directory of treedir
    parent_dir = os.path.dirname(args.directory.rstrip('/'))
    dir_name = os.path.basename(args.directory.rstrip('/'))
    
    if args.output:
        out_prefix = os.path.join(parent_dir, args.output)
    else:
        out_prefix = os.path.join(parent_dir, f"{dir_name}.From{args.donor}_Cut{args.cutoff}")
        if args.optional:
            out_prefix += f"_With{args.optional}"
        if args.ignore:
            out_prefix += f"_Ign{args.ignore}"
        if args.ssnode > 1:
            out_prefix += f"_Ssn{args.ssnode}"
            if args.asnode > 2:
                out_prefix += f"Asn{args.asnode}"
        elif args.asnode > 2:
            out_prefix += f"_Asn{args.asnode}"
        if args.outgroupsize > 0:
            out_prefix += f"_OutGrpSz{args.outgroupsize}"
        out_prefix = out_prefix.replace(',', '')
    
    out_dir = f"{out_prefix}.trees"
    out_file = f"{out_prefix}.candidates.txt"
    os.makedirs(out_dir, exist_ok=True)
    
    # BLAST directory
    blast_dir = os.path.join(parent_dir, 'filesdir')
    
    # Process trees
    results = []
    all_hgt_infos = []
    
    print(f"\nProcessing {len(tree_files)} tree files...")
    
    # Progress bar like original
    bar_width = 40
    
    for i, tree_file in enumerate(tree_files):
        result, hgt_infos, _ = process_tree(
            tree_file, args.donor, args.cutoff, args.optional, args.ignore,
            args.ssnode, args.asnode, args.outgroupsize, taxonomy,
            min_receptor, min_donor, blast_dir if os.path.isdir(blast_dir) else ""
        )
        
        if result:
            results.append(result)
            # Copy tree file to output directory
            basename = os.path.basename(tree_file)
            out_path = os.path.join(out_dir, basename)
            with open(tree_file, 'r') as src:
                with open(out_path, 'w') as dst:
                    dst.write(src.read())
            
            # Write ingroup details if requested
            if args.ingroup and hgt_infos:
                ingroup_file = os.path.join(out_dir, f"{basename}.ingroup.txt")
                with open(ingroup_file, 'w') as f:
                    for info in hgt_infos:
                        f.write(info + '\n')
                all_hgt_infos.extend(hgt_infos)
        
        # Progress bar
        progress = (i + 1) / len(tree_files)
        filled = int(bar_width * progress)
        bar = '>' + '-' * (filled - 1) if filled > 0 else ''
        bar = bar.ljust(bar_width, '-')
        pct = f"{progress:.3f}"
        print(f"\r{bar} {pct}", end='', flush=True)
    
    print(f"\r{'>' * (bar_width + 5)}1.000")
    
    # Write results
    with open(out_file, 'w') as f:
        f.write(f"Gene\tNum.Node(support>={args.cutoff})\tNum.Node(support<{args.cutoff})\tTotal\n")
        for r in results:
            f.write(r + '\n')
    
    print(f"{len(results)} trees meet user criteria.")
    print(f"Results written to: {out_file}")
    
    # Write HGT info if we have any
    if all_hgt_infos:
        # Get filestring from parent directory name (e.g., "sample.faa_dir" -> "sample.faa")
        work_name = hgt_stem(parent_dir)
        hgt_info_file = os.path.join(parent_dir, f"HGT_{work_name}.info.txt")
        
        with open(hgt_info_file, 'a') as f:
            # Write header if file is empty
            if os.path.getsize(hgt_info_file) == 0:
                f.write("#GeneName\trole\tDonorNode\tDNtime\tReceptorNode\tRNtime\tMMSH_OUT\tMMSH_IN\tAI(CHE)\thU(CHS)\thBL(CHBL)\tNodeLevel\n")
            for info in all_hgt_infos:
                f.write(info + '\n')
        print(f"HGT info written to: {hgt_info_file}")

if __name__ == "__main__":
    main()
