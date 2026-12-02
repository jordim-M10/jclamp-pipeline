import neo

reader = neo.io.AxonIO(filename="data/2_01_A01.abf")

# Read lazily — gets structure without loading full data
block = reader.read_block(lazy=True)

print("=" * 50)
print("FILE STRUCTURE (lazy read)")
print("=" * 50)
print("Number of segments (sweeps):", len(block.segments))

seg = block.segments[0]
print("Number of analog signals in sweep 0:", len(seg.analogsignals))
for i, sig in enumerate(seg.analogsignals):
    print(f"  Signal {i}: shape={sig.shape}, units={sig.units}")

# Also check the raw header's channel info
print()
print("Signal channels detected by neo:")
print(reader.header['signal_channels'])
