# approval_grind.sh: builds and runs approval_grind.cpp against the logged design's reference approval prover
cd "$(dirname "$0")" || exit; C=../../../systems/logged-design/chain/approval
grep -m1 'model name' /proc/cpuinfo
g++ -std=c++17 -O3 -march=native -fno-strict-aliasing -w -I$C approval_grind.cpp -o approval_grind && ./approval_grind
