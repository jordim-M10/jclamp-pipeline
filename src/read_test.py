import pyabf

# Load the file
abf = pyabf.ABF("data/2_01_A01.abf")

# Print a summary of what pyabf found
print("=" * 50)
print("FILE LOADED SUCCESSFULLY")
print("=" * 50)
print(abf)                      # overall summary
print()
print("ABF version:", abf.abfVersion)
print("Number of sweeps:", abf.sweepCount)
print("Number of channels:", abf.channelCount)
print("Sampling rate (Hz):", abf.dataRate)
print("Sweep length (points):", abf.sweepPointCount)
print("Channel units:", abf.adcUnits)
print("Channel labels:", abf.adcNames)
print("Protocol file:", abf.protocol)
