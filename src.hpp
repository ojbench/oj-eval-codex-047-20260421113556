#ifndef PPCA_SRC_HPP
#define PPCA_SRC_HPP
#include "math.h"

class Monitor; // forward declaration

class Controller {

public:
    Controller(const Vec &_pos_tar, double _v_max, double _r, int _id, Monitor *_monitor) {
        pos_tar = _pos_tar;
        v_max = _v_max;
        r = _r;
        id = _id;
        monitor = _monitor;
    }

    void set_pos_cur(const Vec &_pos_cur) {
        pos_cur = _pos_cur;
    }

    void set_v_cur(const Vec &_v_cur) {
        v_cur = _v_cur;
    }

private:
    int id;
    Vec pos_tar;
    Vec pos_cur;
    Vec v_cur;
    double v_max, r;
    Monitor *monitor;

    static Vec clamp_vec(const Vec &v, double max_len) {
        double n = v.norm();
        if (!(n==n) || n <= 1e-12) return Vec();
        if (n <= max_len) return v;
        return v * (max_len / n);
    }

    bool candidate_safe(const Vec &vtest) const {
        int n_robot = monitor ? monitor->get_robot_number() : 0;
        for (int j = 0; j < n_robot; ++j) {
            if (j == id) continue;
            Vec pj = monitor->get_pos_cur(j);
            Vec vj = monitor->get_v_cur(j);
            double rj = monitor->get_r(j);
            Vec delta_pos = pos_cur - pj;
            Vec delta_v = vtest - vj;
            double project = (-delta_pos).dot(delta_v);
            if (project >= 0) {
                continue;
            }
            double dvnorm = delta_v.norm();
            double delta_r = r + rj;
            if (dvnorm <= 1e-12) {
                Vec end_rel = (pos_cur + vtest * TIME_INTERVAL) - (pj + vj * TIME_INTERVAL);
                double min_dis_sqr = end_rel.norm_sqr();
                if (min_dis_sqr <= delta_r * delta_r - EPSILON) return false;
                continue;
            }
            project /= -dvnorm;
            double min_dis_sqr;
            if (project < dvnorm * TIME_INTERVAL) {
                min_dis_sqr = delta_pos.norm_sqr() - project * project;
            } else {
                min_dis_sqr = (delta_pos + delta_v * TIME_INTERVAL).norm_sqr();
            }
            if (min_dis_sqr <= delta_r * delta_r - EPSILON) {
                return false;
            }
        }
        return true;
    }

public:

    Vec get_v_next() {
        Vec to_tar = pos_tar - pos_cur;
        if (!(to_tar.x==to_tar.x) || !(to_tar.y==to_tar.y)) return Vec();
        if (to_tar.norm_sqr() <= EPSILON * EPSILON) return Vec();

        double desired = v_max;
        double dist = to_tar.norm();
        if (dist / TIME_INTERVAL < desired) desired = dist / TIME_INTERVAL;
        if (desired < 0) desired = 0;

        double speed_levels[] = {desired, desired * 0.7, desired * 0.4, desired * 0.2};
        Vec base_dir = to_tar.normalize();
        double angles[] = {0.0, 0.4, -0.4, 0.8, -0.8, 1.2, -1.2};

        for (double sp : speed_levels) {
            double speed = sp;
            if (speed > v_max) speed = v_max;
            for (double ang : angles) {
                double c = std::cos(ang), s = std::sin(ang);
                Vec dir(base_dir.x * c - base_dir.y * s, base_dir.x * s + base_dir.y * c);
                Vec vcand = clamp_vec(dir * speed, v_max - 1e-6);
                if (vcand.norm_sqr() >= v_max * v_max + EPSILON) continue;
                if (candidate_safe(vcand)) {
                    return vcand;
                }
            }
        }
        return Vec();
    }
};

#endif //PPCA_SRC_HPP
