#pragma once
#include <string>
#include <chrono>
#include <iostream>
#include <limits>
#include <iomanip>
#include <sstream>
#include <time.h>

class ProcessCpuTimer {
public:
    ProcessCpuTimer() { reset(); }
    void reset() { clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &start_); }
    double elapsed_s() const {
        timespec end{};
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &end);
        return static_cast<double>(end.tv_sec - start_.tv_sec) +
               static_cast<double>(end.tv_nsec - start_.tv_nsec) / 1e9;
    }
private:
    timespec start_{};
};

class Timer {
public:
    Timer(const std::string& name = "") : name_(name), time_limit_s_(std::numeric_limits<double>::infinity()), start_(std::chrono::high_resolution_clock::now()) {}
    void reset() { start_ = std::chrono::high_resolution_clock::now(); }
    void set_time_limit_s(double s) { time_limit_s_ = s; }
    double elapsed_ms() const { auto end = std::chrono::high_resolution_clock::now(); std::chrono::duration<double, std::milli> diff = end - start_; return diff.count(); }
    double elapsed_s() const { return elapsed_ms() / 1000.0; }
    double time_limit_s() const { return time_limit_s_; }
    void print_elapsed() const {
        std::cout.setf(std::ios::fixed);
        std::cout << std::setprecision(4);
        if (name_.empty()) {
            std::cout << "Elapsed time: " << elapsed_ms() << " ms\n";
        } else {
            std::cout << "[" << name_ << "] Elapsed time: " << elapsed_ms() << " ms\n";
        }
    }
    std::string elapsed_s_str(int precision = 4) const {
        std::ostringstream oss;
        oss.setf(std::ios::fixed);
        oss << std::setprecision(precision) << elapsed_s();
        return oss.str();
    }
    std::string elapsed_ms_str(int precision = 4) const {
        std::ostringstream oss;
        oss.setf(std::ios::fixed);
        oss << std::setprecision(precision) << elapsed_ms();
        return oss.str();
    }
private:
    std::string name_;
    double time_limit_s_;
    std::chrono::time_point<std::chrono::high_resolution_clock> start_;
};
