import time
from alignment import align
from pathlib import Path
import matplotlib.pyplot as plt

test_files = Path('test_files')

def read_sequence(file_path):
    return ''.join(file_path.read_text().splitlines())

seq1_file = test_files / 'bovine_coronavirus.txt'
seq2_file = test_files / 'murine_hepatitus.txt'

seq1_full = read_sequence(seq1_file)
seq2_full = read_sequence(seq2_file)

print("Testing Unrestricted Alignment")
print("=" * 50)

unrestricted_sizes = [500, 1000, 1500, 2000, 2500, 3000]
unrestricted_times = []

for n in unrestricted_sizes:
    seq1 = seq1_full[:n]
    seq2 = seq2_full[:n]
    
    start = time.time()
    score, _, _ = align(seq1, seq2)
    end = time.time()
    
    elapsed_ms = (end - start) * 1000
    unrestricted_times.append(elapsed_ms)
    print(f"N={n}: {elapsed_ms:.2f} ms, score={score}")

print("\nTesting Banded Alignment")
print("=" * 50)

banded_sizes = [100, 1000, 5000, 10000, 15000, 20000, 25000, 30000]
banded_times = []

for n in banded_sizes:
    seq1 = seq1_full[:n]
    seq2 = seq2_full[:n]
    
    start = time.time()
    score, _, _ = align(seq1, seq2, banded_width=3)
    end = time.time()
    
    elapsed_ms = (end - start) * 1000
    banded_times.append(elapsed_ms)
    print(f"N={n}: {elapsed_ms:.2f} ms, score={score}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

ax1.plot(unrestricted_sizes, unrestricted_times, 'o-', label='Empirical')
ax1.set_xlabel('Sequence Length (n)')
ax1.set_ylabel('Time (ms)')
ax1.set_title('Unrestricted Alignment Performance')
ax1.legend()
ax1.grid(True)

ax2.plot(banded_sizes, banded_times, 'o-', label='Empirical', color='orange')
ax2.set_xlabel('Sequence Length (n)')
ax2.set_ylabel('Time (ms)')
ax2.set_title('Banded Alignment Performance')
ax2.legend()
ax2.grid(True)

plt.tight_layout()
plt.savefig('alignment_performance.png', dpi=150)
print("\nPlots saved to alignment_performance.png")

print("\nUnrestricted data for report:")
print("| N    | time (ms) |")
print("|------|-----------|")
for n, t in zip(unrestricted_sizes, unrestricted_times):
    print(f"| {n} | {t:.2f} |")

print("\nBanded data for report:")
print("| N     | time (ms) |")
print("|-------|-----------|")
for n, t in zip(banded_sizes, banded_times):
    print(f"| {n} | {t:.2f} |")

