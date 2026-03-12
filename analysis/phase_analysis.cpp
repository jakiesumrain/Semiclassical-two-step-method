#define _CRT_SECURE_NO_WARNINGS
#include <iostream>
#include <fstream>
#include <iomanip>
#include <thread>
#include <mutex>
#include <ctime>
#include <chrono>
#include <complex>
#include <vector>
#include <fmt/core.h>
#include <xtensor/xarray.hpp>
#include <xtensor/xcsv.hpp>
#include <xtensor/xnpy.hpp>


using cmplx_array = xt::xarray<std::complex<double>>;
using real_array = xt::xarray<double>;

std::mutex mtx;

constexpr double	pi = 3.1415926;
//constexpr double	omega = 0.05695;
constexpr int		ndx = 1000;
constexpr int		ndy = 1000;
constexpr int		ndz = 1000;
constexpr double	pxmin = -2.0;
constexpr double 	pxmax = 2.0;
constexpr double 	pymin = -2.0;
constexpr double 	pymax = 2.0;
constexpr double	pzmin = -2.0;
constexpr double 	pzmax = 2.0;
constexpr double 	stepx = (pxmax - pxmin) / ndx;
constexpr double 	stepy = (pymax - pymin) / ndy;
constexpr double 	stepz = (pzmax - pzmin) / ndz;

cmplx_array dist = xt::zeros<std::complex<double>>({ ndx, ndy, ndz });

int counts = 0;

//void data_processing(array& dist, std::string fileName, int num) {
void data_processing(std::string fileName, int num) {
	//std::string filename03("../../../two_step_simulation/two_dim/electron");
	std::ifstream file01;
	std::ifstream file02;
	std::ifstream file03;
	std::ifstream file05;
	//char file_postfix[10];
	//snprintf(file_postfix, sizeof(file_postfix), "%03d", num);
	//std::string file_path03 = filename03 + std::string(file_postfix) + std::string(".txt");
	file01.open(fileName + fmt::format("/t0rat{:03d}.txt", num));
	file02.open(fileName + fmt::format("/ini{:03d}.txt", num));
	file03.open(fileName + fmt::format("/electron{:03d}.txt", num));
	file05.open(fileName + fmt::format("/counts{:03d}.txt", num));

	double t0, wt, x0, y0, z0, px0, py0, pz0, tmp;

	double x, y, z, px, py, pz, phase;
	int count;

	file05 >> count;

	mtx.lock();
	counts += count;
	mtx.unlock();

	while (file03 >> x >> y >> z >> px >> py >> pz >> phase) {
		//std::cout << "test" << std::endl;
		file01 >> t0 >> wt;
		file02 >> x0 >> y0 >> z0 >> px0 >> py0 >> pz0;

		auto p = std::sqrt(px * px + py * py + pz * pz);
		auto r = std::sqrt(x * x + y * y + z * z);
		auto Ek = p * p / 2.0 - 1.0 / r;
		if (Ek < 0.0) continue;



		auto lx = y * pz - z * py;
		auto ly = z * px - x * pz;
		auto lz = x * py - y * px;
		auto ax = py * lz - pz * ly - x / r;
		auto ay = pz * lx - px * lz - y / r;
		auto az = px * ly - py * lx - z / r;

		auto l = std::sqrt(lx * lx + ly * ly + lz * lz);

		auto b = 1.0 / 2.0 / Ek;
		auto g = std::sqrt(1.0 + 2.0 * Ek * l * l);
		auto tmp = (x * px + y * py + z * pz) / g / std::sqrt(b);
		phase += -std::sqrt(b) * (std::log(g) + std::log(tmp + std::sqrt(tmp * tmp + 1)));

		px = -(2 * Ek * (ay * lz - az * ly) + std::sqrt(2 * Ek) * ax) / (2 * Ek * l * l + 1);
		py = -(2 * Ek * (az * lx - ax * lz) + std::sqrt(2 * Ek) * ay) / (2 * Ek * l * l + 1);
		pz = -(2 * Ek * (ax * ly - ay * lx) + std::sqrt(2 * Ek) * az) / (2 * Ek * l * l + 1);

		if ((px < pxmax) && (px > pxmin) && (py < pymax) && (py > pymin) && (pz < pzmax) && (pz > pzmin)) {
			auto npx = (int)(std::floor((px - pxmin) / stepx));
			auto npy = (int)(std::floor((py - pymin) / stepy));
			auto npz = (int)(std::floor((pz - pzmin) / stepz));

			mtx.lock();
			dist(npx, npy, npz) += std::complex<double>(std::cos(phase), std::sin(phase));
			mtx.unlock();
		}


	}
	//std::cout << count << " lines are processed";
	file01.close();
	file02.close();
	file03.close();
	file05.close();
}

int main() {
	auto start = std::chrono::system_clock::now();
	time_t start_time = std::chrono::system_clock::to_time_t(start);
	std::cout << "started computation at " << ctime(&start_time);


	std::string pathToFiles("..");

	constexpr int numprocs = 10;

	std::vector<std::thread> threads;
	for (int i = 0; i != numprocs; ++i) {
		auto s = pathToFiles;
		std::cout << s << std::endl;
		threads.push_back(std::thread(data_processing, s, i));
	}
	for (auto& th : threads) {
		th.join();
	}

	auto prob = xt::sum(xt::pow(xt::abs(dist), 2), {2});

	xt::dump_npy("out.npy", prob);

	std::ofstream cnts("./counts.txt");
	if (cnts.is_open()) {
		cnts << counts << std::endl;
		cnts.close();
	}

	auto end = std::chrono::system_clock::now();
	std::chrono::duration<double> elapsed_seconds = end - start;
	time_t end_time = std::chrono::system_clock::to_time_t(end);
	std::cout << "finished computation at " << ctime(&end_time)
		<< "elapsed time: " << elapsed_seconds.count() << "s"
		<< std::endl;
}
