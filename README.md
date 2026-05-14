cat > README.md << 'EOF'
# 🧪 Multiplicity-Dependent K*(892)± Reconstruction Framework

A streamlined ROOT/C++ analysis macro implementing event-mixing background subtraction and multiplicity-differential yield extraction. Built as focused preparation for the **BEACON project** (NCN OPUS 2024/55/B/ST2/01643) at Warsaw University of Technology, directly inspired by recent ALICE publications from Dr. Małgorzata Janik's group.

## 🎯 Physics Motivation
This framework replicates core techniques from:
- **ALICE 1**: *K*(892)± multiplicity dependence in pp at √s = 13 TeV* (Phys. Lett. B 874, 2026)  
- **ALICE 2**: *Ξc⁺, Ξc⁰ multiplicity dependence in pp at √s = 13 TeV* (JHEP 12, 2025)

Key capabilities:
- ✅ Event-mixing background suppression with multiplicity-matched pools
- ✅ Integral normalization & signal extraction via Same−Mixed subtraction
- ✅ Multiplicity-differential yield & significance calculation
- ✅ Publication-style 4-panel visualization (log-scale for peak visibility)
- ✅ O2-inspired modular design (easily extensible to D⁰-hadron correlations)

## 🚀 How to Run
```bash
# Requirements: ROOT ≥ 6.24
root -l -b -q RunAnalysis.C