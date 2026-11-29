"""Compile direct, all-real, on-the-fly two-neighbor/truth-hull propagation. No modular residue or precomputed permissive label search. Compile utility only."""
from pathlib import Path
import subprocess
h=Path(__file__).resolve().parent;s=(h/'three_source_one_triple.cpp').read_text();src=s[:s.index('struct Edge{')]+(h/'exact_native_grid_trie.hpp').read_text();p=h/'exact_native_grid_trie.cpp';p.write_text(src);subprocess.run(['g++','-std=c++17','-O3',p,'-o','/tmp/ico_native_true_trie'],check=True)
