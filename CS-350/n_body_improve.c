#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include <time.h>
#define N 100
#define thread 6
struct Vector3
{
    double x;
    double y;
    double z;
};
struct Particle
{
    struct Vector3 velocity;
    struct Vector3 position;
    struct Vector3 acceleration;
    double mass;
};
void set_velocity(struct Particle *p, double x, double y, double z)
{
    struct Vector3 vel = {x, y, z};
    p->velocity = vel;
}
void set_position(struct Particle *p, double x, double y, double z)
{
    struct Vector3 pos = {x, y, z};
    p->position = pos;
}
void set_acceleration(struct Particle *p, double x, double y, double z)
{
    struct Vector3 acc = {x, y, z};
    p->acceleration = acc;
}
double kinetic_energy(struct Particle *particles)
{
    double energy = 0.0;

    for (int i = 0; i < N; i++)
    {
        energy += (particles + i)->mass * ((particles + i)->velocity.x * (particles + i)->velocity.x + (particles + i)->velocity.y * (particles + i)->velocity.y + (particles + i)->velocity.z * (particles + i)->velocity.z) / 2;
    }

    return energy;
}
double potential_energy(struct Particle *particles, double softener, double gravity)
{
    double energy = 0.0;
    for (int i = 0; i < N; i++)
    {
        for (int j = i + 1; j < N; j++)
        {
            double distance_unit_x = ((particles + i)->position.x - (particles + j)->position.x);

            double distance_unit_y = ((particles + i)->position.y - (particles + j)->position.y);

            double distance_unit_z = ((particles + i)->position.z - (particles + j)->position.z);

            double distance = sqrt(distance_unit_x * distance_unit_x + distance_unit_y * distance_unit_y + distance_unit_z * distance_unit_z + softener * softener);

            energy += -gravity * (particles + i)->mass * (particles + j)->mass / distance;
        }
    }
    return energy;
}
void nbody(struct Particle *particles, double dt, double gravity, double softener, struct Vector3 *prev_acceleration)
{
    // Set the position relative to the old acceleration
    // Store the a(n-1)
    // Set the acceleration 0 to calculate the new acceleration value
    for (int i = 0; i < N; i++)
    {
        set_position((particles + i), 0.5 * (particles + i)->acceleration.x * dt * dt + (particles + i)->velocity.x * dt + (particles + i)->position.x, 0.5 * (particles + i)->acceleration.y * dt * dt + (particles + i)->velocity.y * dt + (particles + i)->position.y, 0.5 * (particles + i)->acceleration.z * dt * dt + (particles + i)->velocity.z * dt + (particles + i)->position.z);
        *(prev_acceleration + i) = (particles + i)->acceleration;
        set_acceleration((particles + i), 0.0, 0.0, 0.0);
    }
    // Calculate the new acceleration value

#pragma omp parallel num_threads(thread)
    {
        struct Vector3 *acc = calloc(N, sizeof(struct Vector3));
#pragma omp for schedule(static)
        for (int i = 0; i < N; i++)
        {
            for (int j = i + 1; j < N; j++)
            {
                double distance_unit_x = ((particles + i)->position.x - (particles + j)->position.x);

                double distance_unit_y = ((particles + i)->position.y - (particles + j)->position.y);

                double distance_unit_z = ((particles + i)->position.z - (particles + j)->position.z);

                double distance = sqrt(distance_unit_x * distance_unit_x + distance_unit_y * distance_unit_y + distance_unit_z * distance_unit_z);

                double r2 = distance * distance + softener * softener;

                double acceleration_x = -((particles + j)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

                double acceleration_y = -((particles + j)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

                double acceleration_z = -((particles + j)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

                (acc + i)->x += acceleration_x;
                (acc + i)->y += acceleration_y;
                (acc + i)->z += acceleration_z;

                acceleration_x = -((particles + i)->mass) * acceleration_x / ((particles + j)->mass);

                acceleration_y = -((particles + i)->mass) * acceleration_y / ((particles + j)->mass);

                acceleration_z = -((particles + i)->mass) * acceleration_z / ((particles + j)->mass);

                (acc + j)->x += acceleration_x;
                (acc + j)->y += acceleration_y;
                (acc + j)->z += acceleration_z;
            }
        }
#pragma omp critical
        {
            for (int i = 0; i < N; i++)
            {
                set_acceleration(particles + i, (acc + i)->x + (particles + i)->acceleration.x, (acc + i)->y + (particles + i)->acceleration.y, (acc + i)->z + (particles + i)->acceleration.z);
            }
            free(acc);
        }
    }

    // Calculate the velocity with respect to the new acceleration and old acceleration
    for (int i = 0; i < N; i++)
    {
        set_velocity((particles + i), 0.5 * ((particles + i)->acceleration.x + (prev_acceleration + i)->x) * dt + (particles + i)->velocity.x, 0.5 * ((particles + i)->acceleration.y + (prev_acceleration + i)->y) * dt + (particles + i)->velocity.y, 0.5 * ((particles + i)->acceleration.z + (prev_acceleration + i)->z) * dt + (particles + i)->velocity.z);
    }
}
int main(void)
{
    FILE *fptr = fopen("100particles.txt", "r");
    char str[100];
    double vx, vy, vz, px, py, pz, mass;
    struct Particle array[N];
    int a = 0;
    while (fgets(str, 100, fptr) != NULL)
    {
        sscanf(str, "%lf %lf %lf %lf %lf %lf %lf\n", &vx, &vy, &vz, &px, &py, &pz, &mass);
        (array + a)->velocity.x = vx;
        (array + a)->velocity.y = vy;
        (array + a)->velocity.z = vz;
        (array + a)->position.x = px;
        (array + a)->position.y = py;
        (array + a)->position.z = pz;
        (array + a)->acceleration.x = 0.0;
        (array + a)->acceleration.y = 0.0;
        (array + a)->acceleration.z = 0.0;
        (array + a)->mass = mass;
        a++;
    }
    fclose(fptr);
    // struct Particle array[N] = {
    //     {.velocity = {-1.5, 0.8, -0.2},
    //      .position = {5.0, -3.0, 10.0},
    //      .mass = 10.5},

    //     {.velocity = {0.5, -1.2, 0.9},
    //      .position = {-8.0, 4.5, -2.0},
    //      .mass = 25.3},

    //     {.velocity = {-0.1, 0.5, -0.8},
    //      .position = {2.0, -9.0, 5.5},
    //      .mass = 8.0},

    //     {.velocity = {1.2, -0.3, 0.6},
    //      .position = {-5.0, 7.0, -4.0},
    //      .mass = 45.0},

    //     {.velocity = {-0.8, 1.1, -0.4},
    //      .position = {9.0, -2.5, 3.0},
    //      .mass = 12.7},

    //     {.velocity = {0.9, -0.6, 0.3},
    //      .position = {-3.5, 8.0, -6.5},
    //      .mass = 18.2},

    //     {.velocity = {-1.0, 0.4, -0.9},
    //      .position = {6.5, -5.0, 2.0},
    //      .mass = 30.1},

    //     {.velocity = {0.6, -0.9, 0.7},
    //      .position = {-2.0, 4.5, -8.0},
    //      .mass = 15.5},

    //     {.velocity = {-0.3, 0.7, -0.5},
    //      .position = {8.0, -6.0, 4.0},
    //      .mass = 22.0},
    //     {.velocity = {1.0, -0.5, 0.8},
    //      .position = {-7.0, 3.0, -5.0},
    //      .mass = 40.2},
    //     {.velocity = {-0.7, 0.9, -0.3},
    //      .position = {4.5, -8.5, 6.0},
    //      .mass = 11.0},

    //     {.velocity = {0.4, -1.0, 0.5},
    //      .position = {-9.5, 6.5, -3.0},
    //      .mass = 28.5},

    //     {.velocity = {-0.9, 0.6, -0.7},
    //      .position = {3.0, -4.0, 7.5},
    //      .mass = 16.8},

    //     {.velocity = {0.8, -0.2, 0.9},
    //      .position = {-5.5, 9.0, -7.0},
    //      .mass = 35.4},

    //     {.velocity = {-0.2, 0.8, -0.6},
    //      .position = {7.5, -3.5, 4.5},
    //      .mass = 9.5},

    //     {.velocity = {1.1, -0.7, 0.4},
    //      .position = {-4.0, 2.5, -9.0},
    //      .mass = 20.3},

    //     {.velocity = {-0.6, 0.3, -0.8},
    //      .position = {5.5, -7.0, 3.5},
    //      .mass = 14.2},

    //     {.velocity = {0.5, -0.8, 0.6},
    //      .position = {-6.0, 5.0, -4.5},
    //      .mass = 32.1},

    //     {.velocity = {-0.8, 0.5, -0.4},
    //      .position = {2.5, -6.5, 8.0},
    //      .mass = 19.7},

    //     {.velocity = {0.3, -0.4, 0.5},
    //      .position = {-8.5, 3.5, -6.0},
    //      .mass = 27.9}};

    double gravity = 10.0; // 6.6743;
    double softener = 0.98 * pow(N, -0.26);
    double dt = 0.001; // 0.001953125; // 2^-9
    struct Vector3 *prev_acceleration = malloc(N * sizeof(struct Vector3));
    printf("Kinetic and potential energy: %lf\n", potential_energy(array, softener, gravity) + kinetic_energy(array));

    // Calculate the initial acceleration

    for (int i = 0; i < N; i++)
    {
        for (int j = i + 1; j < N; j++)
        {
            double distance_unit_x = ((array + i)->position.x - (array + j)->position.x);

            double distance_unit_y = ((array + i)->position.y - (array + j)->position.y);

            double distance_unit_z = ((array + i)->position.z - (array + j)->position.z);

            double distance = sqrt(distance_unit_x * distance_unit_x + distance_unit_y * distance_unit_y + distance_unit_z * distance_unit_z);

            double r2 = distance * distance + softener * softener;

            double acceleration_x = -((array + j)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

            double acceleration_y = -((array + j)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

            double acceleration_z = -((array + j)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

            set_acceleration(array + i, acceleration_x + (array + i)->acceleration.x, acceleration_y + (array + i)->acceleration.y, acceleration_z + (array + i)->acceleration.z);

            acceleration_x = -((array + i)->mass) * acceleration_x / ((array + j)->mass);

            acceleration_y = -((array + i)->mass) * acceleration_y / ((array + j)->mass);

            acceleration_z = -((array + i)->mass) * acceleration_z / ((array + j)->mass);

            set_acceleration(array + j, acceleration_x + (array + j)->acceleration.x, acceleration_y + (array + j)->acceleration.y, acceleration_z + (array + j)->acceleration.z);
        }
    }

    clock_t start = clock();
    for (int i = 0; i < 100000; i++)
    {
        nbody(array, dt, gravity, softener, prev_acceleration);
        // printf("position x: %f position y: %f position z: %f\n", (array + 10)->position.x, array->position.y, array->position.z);
        //    printf("Kinetic and potential energy: %f\n", potential_energy(array, N, softener, gravity) + kinetic_energy(array));
        if (i % 10000 == 0)
        {
            printf("Kinetic and potential energy: %lf %d\n", potential_energy(array, softener, gravity) + kinetic_energy(array), i);
        }
    }
    clock_t end = clock();
    printf("Time: %f seconds\n", (double)(end - start) / CLOCKS_PER_SEC);
    free(prev_acceleration);
    return 0;
}