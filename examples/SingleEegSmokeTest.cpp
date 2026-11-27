#include "xyshare/devices/eeg/single/SingleBrainPulseBleHandleApi.h"

#include <cmath>
#include <cstdio>
#include <vector>

int main()
{
    SingleEegHandle handle = SingleEeg_Create();
    if (!handle) {
        std::printf("SingleEeg_Create failed\n");
        return 1;
    }

    SingleEeg_setStart(handle);

    std::vector<unsigned char> frame(186, 0);
    frame[0] = 0xFF;
    frame[1] = 0xF2;

    double redPpg[20] = {0};
    double irPpg[20] = {0};
    double eeg[20] = {0};
    double temperature[20] = {0};
    double index[3] = {0};

    SingleEeg_TransData2(handle, frame.data(), static_cast<int>(frame.size()),
                         redPpg, irPpg, eeg, temperature, index);

    double energy[8] = {0};
    double brain[4] = {0};
    SingleEeg_getBrainIndex(handle, energy, brain);

    std::printf("SingleEeg smoke test: hr=%.2f spo2=%.2f perfusion=%.4f\n",
                index[0], index[1], index[2]);
    std::printf("attention=%.2f relaxation=%.2f fatigue=%.2f\n",
                brain[0], brain[1], brain[3]);

    SingleEeg_Destroy(handle);
    return 0;
}
