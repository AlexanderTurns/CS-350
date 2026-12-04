#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <time.h>
#define N 100
int count = 0;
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
double kinetic_energy(struct Particle *particles, int size)
{
    double energy = 0.0;
    for (int i = 0; i < size; i++)
    {
        energy += (particles + i)->mass * ((particles + i)->velocity.x * (particles + i)->velocity.x + (particles + i)->velocity.y * (particles + i)->velocity.y + (particles + i)->velocity.z * (particles + i)->velocity.z) / 2;
    }

    return energy;
}
double potential_energy(struct Particle *particles, int size, double softener, double gravity)
{
    double energy = 0.0;
    for (int i = 0; i < size; i++)
    {
        for (int j = i + 1; j < size; j++)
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
void nbody(struct Particle *particles, int length, double dt, double gravity, double softener, struct Vector3 *prev_acceleration, int isFirst)
{
    // Calculate the initial acceleration
    if (isFirst)
    {
        for (int i = 0; i < length; i++)
        {
            for (int j = i + 1; j < length; j++)
            {
                double distance_unit_x = ((particles + i)->position.x - (particles + j)->position.x);

                double distance_unit_y = ((particles + i)->position.y - (particles + j)->position.y);

                double distance_unit_z = ((particles + i)->position.z - (particles + j)->position.z);

                // printf("x:%f y:%f z:%f\n", distance_unit_x, distance_unit_y, distance_unit_z);

                double distance = sqrt(distance_unit_x * distance_unit_x + distance_unit_y * distance_unit_y + distance_unit_z * distance_unit_z);

                double r2 = distance * distance + softener * softener;

                // printf("acc:%f r2:%f\n", ((particles + j)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2)), sqrt(r2));

                double acceleration_x = -((particles + j)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

                double acceleration_y = -((particles + j)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

                double acceleration_z = -((particles + j)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

                set_acceleration((particles + i), acceleration_x + (particles + i)->acceleration.x, acceleration_y + (particles + i)->acceleration.y, acceleration_z + (particles + i)->acceleration.z);

                // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", i, acceleration_x, acceleration_y, acceleration_z);
                //   printf("Particle %d and %d distance x:%f y:%f z:%f\n", i, j, distance_unit_x, distance_unit_y, distance_unit_z);

                acceleration_x = ((particles + i)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

                acceleration_y = ((particles + i)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

                acceleration_z = ((particles + i)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

                set_acceleration((particles + j), acceleration_x + (particles + j)->acceleration.x, acceleration_y + (particles + j)->acceleration.y, acceleration_z + (particles + j)->acceleration.z);
                // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", j, acceleration_x, acceleration_y, acceleration_z);
                //   printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", i, acceleration_x, acceleration_y, acceleration_z);

                // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", i, (particles + i)->acceleration.x, (particles + i)->acceleration.y, (particles + i)->acceleration.z);
                // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", j, (particles + j)->acceleration.x, (particles + j)->acceleration.y, (particles + j)->acceleration.z);
            }
        }
    }
    // Set the position relative to the old acceleration
    // Store the a(n-1)
    // Set the acceleration 0 to calculate the new acceleration value
    for (int i = 0; i < length; i++)
    {
        set_position((particles + i), 0.5 * (particles + i)->acceleration.x * dt * dt + (particles + i)->velocity.x * dt + (particles + i)->position.x, 0.5 * (particles + i)->acceleration.y * dt * dt + (particles + i)->velocity.y * dt + (particles + i)->position.y, 0.5 * (particles + i)->acceleration.z * dt * dt + (particles + i)->velocity.z * dt + (particles + i)->position.z);
        *(prev_acceleration + i) = (particles + i)->acceleration;
        // printf("Particle %d position(n-1) x:%f y:%f z:%f\n", i, (particles + i)->position.x, (particles + i)->position.y, (particles + i)->position.z);
        // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", i, (particles + i)->acceleration.x, (particles + i)->acceleration.y, (particles + i)->acceleration.z);
        set_acceleration((particles + i), 0.0, 0.0, 0.0);
        // printf("Particle %d acceleration(n-1) x:%f y:%f z:%f\n", i, (prev_acceleration + i)->x, (prev_acceleration + i)->y, (prev_acceleration + i)->z);
    }
    // Calculate the new acceleration value
    for (int i = 0; i < length; i++)
    {
        for (int j = i + 1; j < length; j++)
        {
            double distance_unit_x = ((particles + i)->position.x - (particles + j)->position.x);

            double distance_unit_y = ((particles + i)->position.y - (particles + j)->position.y);

            double distance_unit_z = ((particles + i)->position.z - (particles + j)->position.z);

            double distance = sqrt(distance_unit_x * distance_unit_x + distance_unit_y * distance_unit_y + distance_unit_z * distance_unit_z);

            double r2 = distance * distance + softener * softener;

            double acceleration_x = -((particles + j)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

            double acceleration_y = -((particles + j)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

            double acceleration_z = -((particles + j)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

            set_acceleration((particles + i), acceleration_x + (particles + i)->acceleration.x, acceleration_y + (particles + i)->acceleration.y, acceleration_z + (particles + i)->acceleration.z);

            acceleration_x = ((particles + i)->mass) * distance_unit_x * gravity / (r2 * sqrt(r2));

            acceleration_y = ((particles + i)->mass) * distance_unit_y * gravity / (r2 * sqrt(r2));

            acceleration_z = ((particles + i)->mass) * distance_unit_z * gravity / (r2 * sqrt(r2));

            set_acceleration((particles + j), acceleration_x + (particles + j)->acceleration.x, acceleration_y + (particles + j)->acceleration.y, acceleration_z + (particles + j)->acceleration.z);
            count++;
        }
    }
    // Calculate the velocity with respect to the new acceleration and old acceleration
    for (int i = 0; i < length; i++)
    {
        // printf("Particle %d acceleration(n) x:%f y:%f z:%f\n", i, (particles + i)->acceleration.x, (particles + i)->acceleration.y, (particles + i)->acceleration.z);
        set_velocity((particles + i), 0.5 * ((particles + i)->acceleration.x + (prev_acceleration + i)->x) * dt + (particles + i)->velocity.x, 0.5 * ((particles + i)->acceleration.y + (prev_acceleration + i)->y) * dt + (particles + i)->velocity.y, 0.5 * ((particles + i)->acceleration.z + (prev_acceleration + i)->z) * dt + (particles + i)->velocity.z);
        // printf("Particle %d velocity(n) x:%f y:%f z:%f\n", i, (particles + i)->velocity.x, (particles + i)->velocity.y, (particles + i)->velocity.z);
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

    int length = sizeof(array) / sizeof(struct Particle);
    double gravity = 10.0;
    double softener = 0.98 * pow(length, -0.26);
    double dt = 0.001; // 2^-9
    struct Vector3 *prev_acceleration = malloc(length * sizeof(struct Vector3));
    printf("Kinetic and potential energy: %f\n", potential_energy(array, length, softener, gravity) + kinetic_energy(array, length));
    clock_t start = clock();
    for (int i = 0; i < 100000; i++)
    {
        nbody(array, length, dt, gravity, softener, prev_acceleration, i < 1);
        // printf("position x: %f position y: %f position z: %f\n", array->position.x, array->position.y, array->position.z);
        if (i % 10000 == 0)
        {
            printf("Kinetic and potential energy: %f %d\n", potential_energy(array, length, softener, gravity) + kinetic_energy(array, length), i);
        }
    }
    clock_t end = clock();
    printf("Time:%f seconds\n", (double)(end - start) / CLOCKS_PER_SEC);
    // printf("Kinetic and potential energy: %f\n", potential_energy(array, length, softener, gravity) + kinetic_energy(array, length));
    printf("%d\n", count);
    free(prev_acceleration);

    return 0;
}