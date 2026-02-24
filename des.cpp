/*CPP**********************************************************************
* FILENAME :        des.cpp
*
* DESCRIPTION :
*       Discrete Element Simulations of bacteria in a rectangular chamber. The
*       spherocylindrical bacteria can move around and push against eachother
*       in this space until they are removed from and of the edges.
*
* AUTHOR : Jeremy Rothschild
* CONTACT : jerben.rothschild@gmail.com
*CPP*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <cmath>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <random>
#include <sstream>
#include <list>
#include <filesystem>
#include <chrono>
#include <iomanip>
#include <set>

#include "intersect.hpp"
#include "bacteria.hpp"
#include "sampled_distribution.hpp"

#define PI 3.14159265359

using namespace std;
using namespace std::chrono;

// ---------------------- RANDOM NUMBER GENERATORS -------------------------

random_device rd;             // could set this to a number for a fixed seed
mt19937 generator(rd());      // random number generator used for cell placement
mt19937 len_generator(rd());  // used for cell lengths
mt19937 ang_generator(rd());  // used for cell angle
mt19937 rad_generator(rd());  // used for radius variation
mt19937 growth_generator(rd()); // used for growth-time variation

float ang = 0.0;       // percentage of angle that varies when cell generated
float len = 0.05;      // percentage of len difference between sister cells
float max_len = 0.1;   // percentage of max length difference from strain avg
float radius = 0.5;    // setting radius value of circular cells here

uniform_real_distribution<double> len_distribution1(-len, len);
uniform_real_distribution<double> ang_distribution(-ang * PI, ang * PI);
uniform_real_distribution<double> uni_length_distribution0(-max_len, max_len);
uniform_real_distribution<double> uni_length_distribution1(-max_len, max_len);

// for radius distribution
normal_distribution<double> rad_distribution(0, 0.125);

// ================== NEW: bounded, peaked-at-1.0 time multiplier =========
// We want a factor f with:
//   - support [0.9, 1.1]
//   - mean ~ 1.0
//   - peaked around 1.0 (not uniform)
// Use truncated normal via rejection sampling: f ~ N(1.0, sigma^2) truncated.
static constexpr double GROWTH_F_MIN   = 0.9;
static constexpr double GROWTH_F_MAX   = 1.1;
static constexpr double GROWTH_F_MEAN  = 1.0;
static constexpr double GROWTH_F_SIGMA = 0.04;  // adjust tightness (0.03–0.05 typical)

std::normal_distribution<double> growth_time_factor_normal(GROWTH_F_MEAN, GROWTH_F_SIGMA);

static inline double sample_time_factor_trunc_normal() {
    double f;
    do {
        f = growth_time_factor_normal(growth_generator);
    } while (f < GROWTH_F_MIN || f > GROWTH_F_MAX);
    return f;
}
// =======================================================================

template <typename T>
int sgn(T val) {
    return (T(0) < val) - (val < T(0));
}

void pnt2line(
    double A_x, double A_y,
    double B_x, double B_y,
    double pnt_x, double pnt_y,
    double &pnt_on_line_x, double &pnt_on_line_y,
    double &dist
) {
    double AB_x = A_x - B_x;
    double AB_y = A_y - B_y;
    double line_length = sqrt(pow(AB_x, 2.0) + pow(AB_y, 2.0));
    double Apnt_x = pnt_x - B_x;
    double Apnt_y = pnt_y - B_y;
    double t = (AB_x * Apnt_x + AB_y * Apnt_y) / pow(line_length, 2.0);

    if (t < 0) { t = 0; }
    if (t > 1) { t = 1; }

    pnt_on_line_x = B_x + t * AB_x;
    pnt_on_line_y = B_y + t * AB_y;
    dist = sqrt(pow(pnt_x - pnt_on_line_x, 2.0) + pow(pnt_y - pnt_on_line_y, 2.0));
}

// Defining ceiling function myself to see if this fixes compile errors
constexpr int ceil_div(int num, int den) {
    return (num + den - 1) / den;
}

class Environment; // forward declaration

// Helper: sample a new per-cell growth rate from a baseline (strain) growth rate
// Baseline is (ln2 / 60) from bacteria.hpp.
// Sample f in [0.9,1.1], interpret it as multiplying the time:
//   T_new = 60 * f  ->  r_new = ln2 / (60*f) = (ln2/60) / f = base_rate / f
static inline double sample_growth_rate_from_base(double base_growth_rate) {
    const double f = sample_time_factor_trunc_normal();
    return base_growth_rate / f;
}

// =============================== ABMagent ================================

class ABMagent {
public:
    Environment* environment;
    string label;

    double radius;
    double length;

    // NEW: keep a baseline growth rate (strain-level, e.g. ln(2)/60).
    // This prevents compounding through generations.
    double base_growth_rate;

    // Actual per-cell growth rate used in grow()
    double growth_rate;

    double max_length;
    double split_length;
    double inertia;
    double damping;
    double x;
    double y;
    double angle;
    double vel_x;
    double vel_y;
    double vel_angle;
    double acc_x;
    double acc_y;
    double acc_angle;

    double force_x_prev = 0.0;
    double force_y_prev = 0.0;
    double torque_prev  = 0.0;
    double force_x      = 0.0;
    double force_y      = 0.0;
    double torque       = 0.0;

    ABMagent* prev_ = NULL;
    ABMagent* next_ = NULL;

    ABMagent(
        Environment* environment_,
        double x_, double y_,
        double radius_,
        double max_length_,
        double length_,
        double damping_,
        double vel_x_, double vel_y_,
        double acc_x_, double acc_y_,
        double angle_,
        double inertia_,
        double vel_angle_,
        double base_growth_rate_,
        double growth_rate_,
        string label_,
        double force_x_prev_,
        double force_y_prev_,
        double torque_prev_
    );

    void addForce(double point_x, double point_y,
                  double ext_force_x, double ext_force_y);
    void split0();
    void split1();
    void print();
    void grow(double dt);
    void move(double dt, double damping_lin, double damping_tor);
};

// =============================== Environment ============================

class Environment {
public:
    double dt;
    double save_time;
    double mass = 1.0;
    double beta = 0.8;
    double k_n = 15000000.0;
    double gamma_n = 0.0;
    double gamma_t = 0.0;
    double damping_lin = 200.0 * 60;
    double damping_tor = 200.0 * 60;
    double mu_cc = 0.1;
    double mu_cw = 0.8;
    bool split_bool = false;
    string file_param;
    string file_agents;
    string file_data;
    int nbr_strains = 2;

    static constexpr double CELL_SIZE = 6.0;
    static constexpr double CHANNEL_WIDTH = 44.0;
    static constexpr double CHANNEL_HEIGHT = 12.0;

    static const int NUM_CELLS_WIDTH  = 2 + ceil_div(CHANNEL_WIDTH,  CELL_SIZE);
    static const int NUM_CELLS_HEIGHT = 2 + ceil_div(CHANNEL_HEIGHT, CELL_SIZE);

    ABMagent* grid_[NUM_CELLS_WIDTH][NUM_CELLS_HEIGHT];

    Environment(double dt_, double save_time_,
                string file_param_, string file_agents_, string file_data_)
    {
        dt = dt_;
        save_time = save_time_;
        file_param = file_param_;
        file_agents = file_agents_;
        file_data = file_data_;

        for (int x = 0; x < NUM_CELLS_WIDTH; x++) {
            for (int y = 0; y < NUM_CELLS_HEIGHT; y++) {
                grid_[x][y] = NULL;
            }
        }
    }

    void add(ABMagent* agent);
    void move(ABMagent* agent, double x_prev, double y_prev);

    void applyForceCell2Cell(ABMagent* agent, ABMagent* other,
                             double point_agent_x, double point_agent_y,
                             double point_other_x, double point_other_y,
                             double dist);

    void applyForceCell2HorizWall(ABMagent* agent,
                                  double point_agent_x, double point_agent_y,
                                  double point_wall_y, double separation);

    void applyForceCell2VertiWall(ABMagent* agent,
                                  double point_agent_x, double point_agent_y,
                                  double point_wall_x, double separation);

    void handleAgent(ABMagent* agent, ABMagent* other);
    void handleAgentHorizWall(ABMagent* agent, double top);
    void handleAgentVertiWall(ABMagent* agent, double right);
    void handleCell(int x, int y);
    void handleCellHorizWall(int x, int y, double top);
    void handleCellVertiWall(int x, int y, double right);
    void handleCellMoveAndGrow(int x, int y);
    void handleCellSplit(int x, int y);
    void handleInteractions();
    int  countNumberAgents();
    void writeSimulationAgents();
    bool writeSimulationData();
    void writeSimulationParameters();
    bool clearGrid();
};

// ----------------------- Environment::add -------------------------------

void Environment::add(ABMagent* agent) {
    if ((agent->x < 0.0 || agent->x > CHANNEL_WIDTH) ||
        (agent->y < 0.0 || agent->y > CHANNEL_HEIGHT))
    {
        return;
    }

    int cellX = floor(agent->x / Environment::CELL_SIZE) + 1;
    int cellY = floor(agent->y / Environment::CELL_SIZE) + 1;

    agent->prev_ = NULL;
    agent->next_ = grid_[cellX][cellY];
    grid_[cellX][cellY] = agent;
    if (agent->next_ != NULL) {
        agent->next_->prev_ = agent;
    }
}

// ----------------------- ABMagent constructor ---------------------------

ABMagent::ABMagent(
    Environment* environment_,
    double x_, double y_,
    double radius_,
    double max_length_,
    double length_,
    double damping_,
    double vel_x_, double vel_y_,
    double acc_x_, double acc_y_,
    double angle_,
    double inertia_,
    double vel_angle_,
    double base_growth_rate_,
    double growth_rate_,
    string label_,
    double force_x_prev_,
    double force_y_prev_,
    double torque_prev_
) {
    environment = environment_;
    x = x_;
    y = y_;
    radius = radius_;
    max_length = max_length_;
    length = length_;
    damping = damping_;
    vel_x = vel_x_;
    vel_y = vel_y_;
    acc_x = acc_x_;
    acc_y = acc_y_;
    angle = angle_;
    vel_angle = vel_angle_;
    inertia = inertia_;

    base_growth_rate = base_growth_rate_;
    growth_rate = growth_rate_;

    label = label_;
    force_x_prev = force_x_prev_;
    force_y_prev = force_y_prev_;
    torque_prev = torque_prev_;

    split_length = max_length;

    environment->add(this);
}

void ABMagent::print() {
    cout << "\n ===== Cell info =====";
    cout << "\n label : " << label;
    cout << "\n length : " << length;
    cout << "\n x : " << x;
    cout << "\n y : " << y;
    cout << "\n angle : " << angle;
    cout << "\n =====================";
}

// ------------------ Environment::writeSimulationParameters --------------

void Environment::writeSimulationParameters() {
    ofstream myfile(file_param);
    string save_items =
        "dt, save_time, mass, beta, k_n, gamma_n, gamma_t, "
        "damping_lin, damping_tor, mu_cc, mu_cw, CELL_SIZE, CHANNEL_WIDTH, "
        "CHANNEL_HEIGHT\n";
    myfile << save_items;
    myfile << dt << ", " << save_time << ", " << mass << ", " << 0.0 << ", "
           << 0.0 << ", " << gamma_n << ", " << gamma_t << ", "
           << damping_lin << ", " << damping_tor << ", "
           << mu_cc << ", " << mu_cw << ", "
           << CELL_SIZE << ", " << CHANNEL_WIDTH << ", " << CHANNEL_HEIGHT
           << "\n";
    myfile.close();
}

// ------------------ Environment::writeSimulationAgents ------------------

void Environment::writeSimulationAgents() {
    ofstream fout;
    fout.open(file_agents, std::ios_base::app);

    ABMagent* agent;
    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            agent = grid_[x][y];
            while (agent != NULL) {
                fout << agent->label << ", " << agent->x << ", " << agent->y
                     << ", " << agent->angle << ", " << agent->length
                     << ", " << agent->radius << ", " << agent->growth_rate
                     << ", " << agent->max_length << ", "
                     << agent->split_length << ", " << agent->inertia
                     << ", " << agent->vel_x << ", " << agent->vel_y
                     << ", " << agent->vel_angle << ", " << agent->acc_x
                     << ", " << agent->acc_y << ", " << agent->damping
                     << "\n";
                agent = agent->next_;
            }
        }
    }
    fout << "\n";
    fout.close();
}

int countDigit(int n) {
    if (n / 10 == 0) return 1;
    return 1 + countDigit(n / 10);
}

// ------------------------ Environment::clearGrid ------------------------

bool Environment::clearGrid() {
    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            ABMagent* temp;
            while (grid_[x][y] != NULL) {
                temp = grid_[x][y];
                grid_[x][y] = grid_[x][y]->next_;
                delete temp;
            }
        }
    }
    return 0;
}

// --------------------- Environment::writeSimulationData -----------------

bool Environment::writeSimulationData() {
    ofstream fout;
    int digits = countDigit(nbr_strains);
    fout.open(file_data, std::ios_base::app);

    ABMagent* agent;
    double tot_length[2] = {0};
    int tot_count[2] = {0};
    bool extinct = false;

    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            agent = grid_[x][y];
            while (agent != NULL) {
                int idx = stoi((agent->label).substr(0, digits));
                if (idx >= 0 && idx < 2) {
                    tot_length[idx] += agent->length;
                    tot_count[idx] += 1;
                }
                agent = agent->next_;
            }
        }
    }

    string str_len = "[";
    for (int i = 0; i < nbr_strains; i++) {
        str_len += to_string(tot_length[i]);
        str_len += ",";
        if (tot_count[i] == 0) {
            extinct = true;
        }
    }
    if (!str_len.empty()) str_len.pop_back();
    str_len += "]";
    fout << str_len << "\n";
    fout.close();

    return extinct;
}

// -------------------------- Environment::move ---------------------------

void Environment::move(ABMagent* agent, double x_prev, double y_prev) {
    int oldCellX = floor(x_prev / Environment::CELL_SIZE) + 1;
    int oldCellY = floor(y_prev / Environment::CELL_SIZE) + 1;

    if ((agent->x < 0.0 || agent->x > CHANNEL_WIDTH) ||
        (agent->y < 0.0 || agent->y > CHANNEL_HEIGHT))
    {
        if (agent->prev_ != NULL) {
            agent->prev_->next_ = agent->next_;
        }
        if (agent->next_ != NULL) {
            agent->next_->prev_ = agent->prev_;
        }
        if (grid_[oldCellX][oldCellY] == agent) {
            grid_[oldCellX][oldCellY] = agent->next_;
        }
        return;
    }

    int cellX = floor(agent->x / Environment::CELL_SIZE) + 1;
    int cellY = floor(agent->y / Environment::CELL_SIZE) + 1;

    if (oldCellX == cellX && oldCellY == cellY) {
        return;
    }

    if (agent->prev_ != NULL) {
        agent->prev_->next_ = agent->next_;
    }
    if (agent->next_ != NULL) {
        agent->next_->prev_ = agent->prev_;
    }
    if (grid_[oldCellX][oldCellY] == agent) {
        grid_[oldCellX][oldCellY] = agent->next_;
    }

    add(agent);
}

// -------------------------- ABMagent::addForce --------------------------

void ABMagent::addForce(double point_x, double point_y,
                        double ext_force_x, double ext_force_y) {
    force_x += ext_force_x;
    force_y += ext_force_y;
    torque += (point_x - x) * ext_force_y - (point_y - y) * ext_force_x;
}

// --------------------------- ABMagent::split0 ---------------------------
// NEW: on division, BOTH resulting cells resample from baseline (no compounding)
void ABMagent::split0() {
    string label_daugh = label;
    label.append("0");
    label_daugh.append("1");

    double x_prev = x;
    double y_prev = y;

    double old_length = length;
    double half_length = old_length / 2.0;

    x += (half_length / 2.0) * cos(angle);
    y += (half_length / 2.0) * sin(angle);

    double x_daugh = x_prev - (half_length / 2.0) * cos(angle);
    double y_daugh = y_prev - (half_length / 2.0) * sin(angle);

    length = half_length;

    double vel_x_daugh = vel_x - vel_angle * (y_daugh - y_prev);
    double vel_y_daugh = vel_y + vel_angle * (x_daugh - x_prev);
    vel_x += vel_angle * (y - y_prev);
    vel_y -= vel_angle * (x - x_prev);

    double vel_angle_daugh = vel_angle;
    double damping_daugh = damping;

    force_x_prev = 0.0;
    force_y_prev = 0.0;
    torque_prev  = 0.0;

    environment->move(this, x_prev, y_prev);

    // NEW: resample growth rates from baseline growth time ~ 60*f
    growth_rate = sample_growth_rate_from_base(base_growth_rate);
    double daughter_growth_rate = sample_growth_rate_from_base(base_growth_rate);

    ABMagent* daughter = new ABMagent(
        environment,
        x_daugh, y_daugh,
        radius,
        max_length,
        half_length,
        damping_daugh,
        vel_x_daugh, vel_y_daugh,
        acc_x, acc_y,
        angle,
        inertia,
        vel_angle_daugh,
        base_growth_rate,
        daughter_growth_rate,
        label_daugh,
        force_x_prev, force_y_prev, torque_prev
    );

    environment->split_bool = true;
}

// --------------------------- ABMagent::split1 ---------------------------
// Same rule as split0
void ABMagent::split1() {
    string label_daugh = label;
    label.append("0");
    label_daugh.append("1");

    double x_prev = x;
    double y_prev = y;

    double old_length = length;
    double half_length = old_length / 2.0;

    x += (half_length / 2.0) * cos(angle);
    y += (half_length / 2.0) * sin(angle);

    double x_daugh = x_prev - (half_length / 2.0) * cos(angle);
    double y_daugh = y_prev - (half_length / 2.0) * sin(angle);

    length = half_length;

    double vel_x_daugh = vel_x - vel_angle * (y_daugh - y_prev);
    double vel_y_daugh = vel_y + vel_angle * (x_daugh - x_prev);
    vel_x += vel_angle * (y - y_prev);
    vel_y -= vel_angle * (x - x_prev);

    double vel_angle_daugh = vel_angle;
    double damping_daugh = damping;

    force_x_prev = 0.0;
    force_y_prev = 0.0;
    torque_prev  = 0.0;

    environment->move(this, x_prev, y_prev);

    // NEW: resample growth rates from baseline (no compounding)
    growth_rate = sample_growth_rate_from_base(base_growth_rate);
    double daughter_growth_rate = sample_growth_rate_from_base(base_growth_rate);

    ABMagent* daughter = new ABMagent(
        environment,
        x_daugh, y_daugh,
        radius,
        max_length,
        half_length,
        damping_daugh,
        vel_x_daugh, vel_y_daugh,
        acc_x, acc_y,
        angle,
        inertia,
        vel_angle_daugh,
        base_growth_rate,
        daughter_growth_rate,
        label_daugh,
        force_x_prev, force_y_prev, torque_prev
    );

    environment->split_bool = true;
}

// ------------------------------ ABMagent::grow --------------------------

void ABMagent::grow(double dt) {
    length *= exp(growth_rate * dt);
}

// ------------------------------ ABMagent::move --------------------------

void ABMagent::move(double dt, double damping_lin, double damping_tor) {
    double reduced_mass = environment->mass * radius *
                          (2.0 * (length - 2 * radius) + (PI * radius));
    reduced_mass = 1.0;

    double x_prev = x;
    double y_prev = y;

    x += dt * force_x / (reduced_mass * damping * damping_lin);
    y += dt * force_y / (reduced_mass * damping * damping_lin);

    double inertia_dt = reduced_mass * pow(length, 2.0) / 12.;
    angle += dt * torque / (inertia_dt * damping * damping_tor);

    force_x = 0.0;
    force_y = 0.0;
    torque = 0.0;

    environment->move(this, x_prev, y_prev);
}

// --------------------- Force application routines ----------------------

void Environment::applyForceCell2Cell(
    ABMagent* agent, ABMagent* other,
    double point_agent_x, double point_agent_y,
    double point_other_x, double point_other_y,
    double dist
) {
    double M_e = mass / 2.0;
    double delta = agent->radius + other->radius - dist;

    double normal_x = (point_agent_x - point_other_x) / dist;
    double normal_y = (point_agent_y - point_other_y) / dist;

    double vel_delta_x = agent->vel_x - other->vel_x +
        (agent->vel_angle * (point_agent_y - agent->y) -
         other->vel_angle * (point_other_y - other->y));

    double vel_delta_y = agent->vel_y - other->vel_y +
        (-agent->vel_angle * (point_agent_x - agent->x) +
         other->vel_angle * (point_other_x - other->x));

    double vel_norm = vel_delta_x * normal_x + vel_delta_y * normal_y;

    double norm_force = k_n * pow(delta, 1.5) - gamma_n * M_e * delta * vel_norm;

    double ext_force_x = norm_force * normal_x;
    double ext_force_y = norm_force * normal_y;

    agent->addForce(point_agent_x, point_agent_y, ext_force_x, ext_force_y);
    other->addForce(point_other_x, point_other_y, -ext_force_x, -ext_force_y);
}

void Environment::applyForceCell2HorizWall(
    ABMagent* agent,
    double point_agent_x, double point_agent_y,
    double point_wall_y, double separation
) {
    double M_e = mass / 2.0;
    double delta = separation;

    double normal_x = 0.0;
    double normal_y = (point_agent_y - point_wall_y) / separation;

    double vel_delta_x = agent->vel_x + agent->vel_angle * (point_agent_y - agent->y);
    double vel_delta_y = agent->vel_y - agent->vel_angle * (point_agent_x - agent->x);

    double vel_norm = vel_delta_x * normal_x + vel_delta_y * normal_y;

    double norm_force = k_n * pow(delta, 1.5) - gamma_n * M_e * delta * vel_norm;

    double ext_force_x = norm_force * normal_x;
    double ext_force_y = norm_force * normal_y;

    agent->addForce(point_agent_x, point_agent_y, ext_force_x, ext_force_y);
}

void Environment::applyForceCell2VertiWall(
    ABMagent* agent,
    double point_agent_x, double point_agent_y,
    double point_wall_x, double separation
) {
    double M_e = mass / 2.0;
    double delta = separation;

    double normal_x = (point_agent_x - point_wall_x) / separation;
    double normal_y = 0.0;

    double vel_delta_x = agent->vel_x + agent->vel_angle * (point_agent_y - agent->y);
    double vel_delta_y = agent->vel_y - agent->vel_angle * (point_agent_x - agent->x);

    double vel_norm = vel_delta_x * normal_x + vel_delta_y * normal_y;

    double norm_force = k_n * pow(delta, 1.5) - gamma_n * M_e * delta * vel_norm;

    double ext_force_x = norm_force * normal_x;
    double ext_force_y = norm_force * normal_y;

    agent->addForce(point_agent_x, point_agent_y, ext_force_x, ext_force_y);
}

// ----------------- Environment::handleAgent / walls / cells -------------

void Environment::handleAgent(ABMagent* agent, ABMagent* other) {
    while (other != NULL) {
        double dist_x = other->x - agent->x;
        double dist_y = other->y - agent->y;
        double dist_centers = sqrt(pow(dist_x, 2) + pow(dist_y, 2));

        if (2.0 * dist_centers < agent->length + other->length) {
            double vector_agent_x =
                (agent->length - 2.0 * agent->radius) * cos(agent->angle) / 2.0;
            double vector_agent_y =
                (agent->length - 2.0 * agent->radius) * sin(agent->angle) / 2.0;
            double vector_other_x =
                (other->length - 2.0 * other->radius) * cos(other->angle) / 2.0;
            double vector_other_y =
                (other->length - 2.0 * other->radius) * sin(other->angle) / 2.0;

            double project_agent =
                (dist_x * vector_agent_x + dist_y * vector_agent_y) / dist_centers;
            double project_other =
                (dist_x * vector_other_x + dist_y * vector_other_y) / dist_centers;

            if (agent->radius + other->radius >
                dist_centers - abs(project_agent) - abs(project_other))
            {
                double point_agent_x[4];
                double point_agent_y[4];
                double point_other_x[4];
                double point_other_y[4];
                double X[4] = {
                    other->x + vector_other_x,
                    other->x - vector_other_x,
                    agent->x + vector_agent_x,
                    agent->x - vector_agent_x
                };
                double Y[4] = {
                    other->y + vector_other_y,
                    other->y - vector_other_y,
                    agent->y + vector_agent_y,
                    agent->y - vector_agent_y
                };
                double dist[4];

                for (int i = 0; i < 4; i++) {
                    if (i > 1) {
                        point_agent_x[i] = X[i];
                        point_agent_y[i] = Y[i];
                        pnt2line(X[0], Y[0], X[1], Y[1],
                                 point_agent_x[i], point_agent_y[i],
                                 point_other_x[i], point_other_y[i],
                                 dist[i]);
                    } else {
                        point_other_x[i] = X[i];
                        point_other_y[i] = Y[i];
                        pnt2line(X[2], Y[2], X[3], Y[3],
                                 point_other_x[i], point_other_y[i],
                                 point_agent_x[i], point_agent_y[i],
                                 dist[i]);
                    }
                }

                int idx_min = distance(begin(dist), min_element(begin(dist), end(dist)));
                if (dist[idx_min] < agent->radius + other->radius) {
                    applyForceCell2Cell(agent, other,
                        point_agent_x[idx_min], point_agent_y[idx_min],
                        point_other_x[idx_min], point_other_y[idx_min],
                        dist[idx_min]);
                }
            }
        }
        other = other->next_;
    }
}

void Environment::handleAgentHorizWall(ABMagent* agent, double top) {
    double vector_agent_y =
        (agent->length - 2.0 * agent->radius) * sin(agent->angle) / 2.0;
    double vector_agent_x =
        (agent->length - 2.0 * agent->radius) * cos(agent->angle) / 2.0;

    double point_agent_x, point_agent_y;

    if (top == 1.0) {
        double sep_cell_wall = agent->y + abs(vector_agent_y) + agent->radius - CHANNEL_HEIGHT;
        if (sep_cell_wall > 0.0) {
            point_agent_y = agent->y + abs(vector_agent_y);
            point_agent_x = agent->x + sgn(vector_agent_y) * vector_agent_x;
            applyForceCell2HorizWall(agent, point_agent_x, point_agent_y,
                                     CHANNEL_HEIGHT, sep_cell_wall);
        }
    }
    if (top == -1.0) {
        double sep_cell_wall = -agent->y + abs(vector_agent_y) + agent->radius;
        if (sep_cell_wall > 0.0) {
            point_agent_y = agent->y - abs(vector_agent_y);
            point_agent_x = agent->x - sgn(vector_agent_y) * vector_agent_x;
            applyForceCell2HorizWall(agent, point_agent_x, point_agent_y,
                                     0.0, sep_cell_wall);
        }
    }
}

void Environment::handleCell(int x, int y) {
    ABMagent* agent = grid_[x][y];
    while (agent != NULL) {
        handleAgent(agent, agent->next_);
        handleAgent(agent, grid_[x][y+1]);
        handleAgent(agent, grid_[x+1][y-1]);
        handleAgent(agent, grid_[x+1][y]);
        handleAgent(agent, grid_[x+1][y+1]);
        agent = agent->next_;
    }
}

void Environment::handleCellHorizWall(int x, int y, double top) {
    ABMagent* agent = grid_[x][y];
    while (agent != NULL) {
        handleAgentHorizWall(agent, top);
        agent = agent->next_;
    }
}

void Environment::handleCellMoveAndGrow(int x, int y) {
    ABMagent* agent = grid_[x][y];
    ABMagent* next_agent;
    while (agent != NULL) {
        next_agent = agent->next_;
        agent->move(dt, damping_lin, damping_tor);
        agent->grow(dt);
        agent = next_agent;
    }
}

void Environment::handleCellSplit(int x, int y) {
    ABMagent* agent = grid_[x][y];
    ABMagent* next_agent;
    while (agent != NULL) {
        next_agent = agent->next_;
        if (agent->length > agent->split_length) {
            if (!agent->label.empty()) {
                if (agent->label[0] == '1') {
                    agent->split1();
                } else if (agent->label[0] == '0') {
                    agent->split0();
                }
            }
        }
        agent = next_agent;
    }
}

void Environment::handleInteractions() {
    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            handleCell(x, y);
        }
    }

    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        handleCellHorizWall(x, 1, -1.0);
        handleCellHorizWall(x, NUM_CELLS_HEIGHT - 2, 1.0);
    }

    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            handleCellMoveAndGrow(x, y);
        }
    }

    for (int x = 1; x < NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < NUM_CELLS_HEIGHT; y++) {
            handleCellSplit(x, y);
        }
    }
}

// ---------------- place_cell: growth-time sampling here -----------------

int place_cell(Environment &enviro, Bacteria &bact,
               int nbr_bact_strains, int seed,
               int &strain_nbr, bool *restart)
{
    ABMagent* agent;
    double x, y, angle, length;
    bool intersect = true;
    bool check_intersect;
    int tried_placement = 0;
    int max_trials = 1000;

    mt19937 cell_placement(seed);
    mt19937 rng(seed);
    uniform_int_distribution<int> gen(1, 1);

    auto sinFunc = [](double x) {
        const double x0 = 0.0;
        const double L  = 44.0;
        return x + 0.75 * L * std::sin(2. * PI * (x - x0) / L - PI / 4.0) / (2.0 * PI);
    };

    Sampled_distribution<> x_dist(sinFunc, 0.0, enviro.CHANNEL_WIDTH);
    uniform_real_distribution<double> y_dist(
        bact.max_length / 2.0,
        enviro.CHANNEL_HEIGHT - bact.max_length / 2.0
    );
    uniform_real_distribution<double> init_angle(0, 2 * PI);

    for (int i = 0; i < nbr_bact_strains; i++) {
        int r = gen(rng);
        for (int j = 0; j < r; j++) {
            length = bact.max_length / 2.0;
            intersect = true;

            while (intersect) {
                intersect = false;
                angle = init_angle(cell_placement);
                x = x_dist(cell_placement);
                y = y_dist(cell_placement);

                for (int gx = 1; gx < enviro.NUM_CELLS_WIDTH; gx++) {
                    for (int gy = 1; gy < enviro.NUM_CELLS_HEIGHT; gy++) {
                        agent = enviro.grid_[gx][gy];
                        while (agent != NULL) {
                            check_intersect = pointsIntersect(
                                x + length / 2 * cos(angle),
                                x - length / 2 * cos(angle),
                                agent->x + agent->length / 2 * cos(agent->angle),
                                agent->x - agent->length / 2 * cos(agent->angle),
                                y + length / 2 * sin(angle),
                                y - length / 2 * sin(angle),
                                agent->y + agent->length / 2 * sin(agent->angle),
                                agent->y - agent->length / 2 * sin(agent->angle)
                            );
                            intersect = (intersect || check_intersect);
                            agent = agent->next_;
                        }
                    }
                }

                tried_placement += 1;
                if (tried_placement > max_trials) {
                    *restart = true;
                    return 0;
                }
            }

            stringstream ss;
            ss << std::setw(countDigit(enviro.nbr_strains))
               << std::setfill('0') << strain_nbr;
            string label = ss.str();

            // NEW: baseline (strain) growth rate from bacteria.hpp
            const double base_growth_rate = bact.growth_rate; // ln(2)/60
            const double cell_growth_rate = sample_growth_rate_from_base(base_growth_rate);

            ABMagent* newBacteriaPntr = new ABMagent(
                &enviro,
                x, y,
                bact.radius,
                bact.max_length,
                bact.length,
                bact.damping,
                0.0, 0.0,
                0.0, 0.0,
                angle,
                bact.inertia,
                0.0,
                base_growth_rate,
                cell_growth_rate,
                label,
                0.0, 0.0, 0.0
            );
        }
        strain_nbr++;
    }

    return 0;
}

// --------------------- initialize_N_strain ------------------------------

int initialize_N_strain(Environment &enviro, int SIM_NUM,
                        int nbr_strains_GFP,
                        int nbr_strains_MCh1,
                        int nbr_strains_MCh2,
                        int nbr_strains_A22,
                        int nbr_strains_bsub,
                        int nbr_strains_circular,
                        int nbr_strains_differentCircular)
{
    EColiGFP ecoliGFP;
    EColiMCh1 ecoliMCh1;
    EColiMCh2 ecoliMCh2;
    EColiA22 ecoliA22;
    BSubt bsubt;
    Circular circular;
    DifferentCircular differentCircular;

    bool restart = true;
    int strain_nbr = 0;
    int SEED = SIM_NUM;

    enviro.nbr_strains = nbr_strains_GFP
                       + nbr_strains_MCh1
                       + nbr_strains_MCh2
                       + nbr_strains_A22
                       + nbr_strains_bsub
                       + nbr_strains_circular
                       + nbr_strains_differentCircular;

    while (restart) {
        strain_nbr = 0;
        restart = false;
        enviro.clearGrid();

        place_cell(enviro, ecoliGFP,      nbr_strains_GFP,      SEED,     strain_nbr, &restart);
        place_cell(enviro, ecoliMCh1,     nbr_strains_MCh1,     SEED + 1, strain_nbr, &restart);
        place_cell(enviro, ecoliMCh2,     nbr_strains_MCh2,     SEED + 2, strain_nbr, &restart);
        place_cell(enviro, ecoliA22,      nbr_strains_A22,      SEED + 3, strain_nbr, &restart);
        place_cell(enviro, bsubt,         nbr_strains_bsub,     SEED + 4, strain_nbr, &restart);
        place_cell(enviro, circular,      nbr_strains_circular, SEED + 5, strain_nbr, &restart);
        place_cell(enviro, differentCircular,
                   nbr_strains_differentCircular, SEED + 6, strain_nbr, &restart);

        SEED += 10000;
    }

    enviro.writeSimulationAgents();
    enviro.writeSimulationData();
    return enviro.nbr_strains;
}

// ------------------------ count_active_strains --------------------------

int count_active_strains(Environment &enviro) {
    std::set<int> active_strains;
    ABMagent* agent;

    for (int x = 1; x < enviro.NUM_CELLS_WIDTH; x++) {
        for (int y = 1; y < enviro.NUM_CELLS_HEIGHT; y++) {
            agent = enviro.grid_[x][y];
            while (agent != NULL) {
                int strain_id = std::stoi(agent->label.substr(0, 1));
                active_strains.insert(strain_id);
                agent = agent->next_;
            }
        }
    }
    return (int)active_strains.size();
}

// ================================= main =================================

int main(int argc, char* argv[]) {
    double dt = 0.00025;
    double save_time = 20.0;
    int nbr_hours = 70;

    string datafolder = "./data";
    int EXP_NUM = atoi(argv[1]);
    int SIM_NUM = atoi(argv[2]);

    string sim_name       = datafolder + "/" + "c_exp_" + to_string(EXP_NUM) + "/";
    string sim_param_file = sim_name + "params.txt";
    string sim_agent_file = sim_name + "sim" + to_string(SIM_NUM) + ".txt";
    string sim_data_file  = sim_name + "sim" + to_string(SIM_NUM) + "_data.txt";

    filesystem::create_directories(sim_name);

    Environment enviro(dt, save_time, sim_param_file, sim_agent_file, sim_data_file);
    enviro.writeSimulationParameters();

    enviro.nbr_strains = initialize_N_strain(
        enviro, SIM_NUM,
        1, 0, 0, 0, 0, 1, 0
    );

    auto start = high_resolution_clock::now();

    int num_sub_iter  = (int)(save_time / dt);
    int num_save_iter = (int)(nbr_hours * 60 / (num_sub_iter * dt));

    for (int i = 0; i < num_save_iter; i++) {
        for (int j = 0; j < num_sub_iter; j++) {
            enviro.handleInteractions();
        }

        enviro.writeSimulationAgents();
        bool fixate = enviro.writeSimulationData();

        int active_strains = count_active_strains(enviro);
        if (active_strains <= 1) {
            cout << "Simulation stopped: only one strain remains." << endl;
            break;
        }
    }

    auto stop = high_resolution_clock::now();
    auto duration = duration_cast<seconds>(stop - start);
    cout << duration.count() << endl;

    return 0;
}
