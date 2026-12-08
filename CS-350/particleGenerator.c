#include <stdio.h>
#include <sodium.h>
int main()
{
    FILE *fptr = fopen("1000particles.txt", "w");
    double vx, vy, vz, px, py, pz, mass;
    for (int i = 0; i < 1000; i++)
    {
        vx = (double)randombytes_uniform(10) / (double)(randombytes_uniform(5) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        vy = (double)randombytes_uniform(10) / (double)(randombytes_uniform(5) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        vz = (double)randombytes_uniform(10) / (double)(randombytes_uniform(5) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        px = (double)randombytes_uniform(109) / (double)(randombytes_uniform(4) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        py = (double)randombytes_uniform(109) / (double)(randombytes_uniform(4) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        pz = (double)randombytes_uniform(109) / (double)(randombytes_uniform(4) + 1) * (randombytes_uniform(4) > 1 ? -1 : 1);
        mass = (double)randombytes_uniform(10) + 1.0 / (double)(randombytes_uniform(3) + 1);
        fprintf(fptr, "%f %f %f %f %f %f %f\n", vx, vy, vz, px, py, pz, mass);
    }
    fclose(fptr);
    return 0;
}