from alignment import align

sequences = {}
with open('lct_exon8.txt', 'r') as f:
    current_name = None
    current_seq = []
    for line in f:
        line = line.strip()
        if line.startswith('>'):
            if current_name:
                sequences[current_name] = ''.join(current_seq)
            current_name = line[1:]
            current_seq = []
        else:
            current_seq.append(line)
    if current_name:
        sequences[current_name] = ''.join(current_seq)

unknown_key = None
for key in sequences.keys():
    if 'unknown' in key.lower():
        unknown_key = key
        break

if unknown_key:
    unknown_seq = sequences[unknown_key]
    print(f"Comparing unknown sequence against known species:\n")
    
    results = []
    for name, seq in sequences.items():
        if name != unknown_key:
            score, _, _ = align(unknown_seq, seq)
            results.append((name, score))
            print(f"{name}: {score}")
    
    print(f"\nBest match (highest score):")
    best = max(results, key=lambda x: x[1])
    print(f"{best[0]}: {best[1]}")
else:
    print("No unknown sequence found")

