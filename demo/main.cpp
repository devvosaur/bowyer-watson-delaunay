#include <iostream>
#include <fstream>
#include <vector>
#include <filesystem>
#include <charconv>
#include "bwd/bowyer_watson_mesher_2d.h"


class Timer
{
	using Clock = std::chrono::steady_clock;
	using TimePoint = Clock::time_point;

	struct Entry
	{
		const char* name;
		TimePoint start;
		TimePoint end;
	};
public:
	Timer(size_t initial_capacity = 32)
		: start{ Clock::now() }
		, entries{}
	{
		if (initial_capacity)
		{
			entries.reserve(initial_capacity);
		}
	}

	// elapsed time from previous mark to now is associated to this mark
	void mark(const char* name)
	{
		entries.emplace_back(name, start, Clock::now());
		start = Clock::now(); // recalculate to avoid tracking timer overhead
	}

	friend std::ostream& operator<<(std::ostream& os, const Timer& t)
	{
		for (const Entry& e : t.entries)
		{
			os << e.name << ": " << std::chrono::duration_cast<std::chrono::microseconds>(e.end - e.start).count() << " us\n";
		}
		return os;
	}

private:
	TimePoint start;
	std::vector<Entry> entries;
};


bool write_obj(std::ostream& os, std::span<const bwd::Vec2> points, std::span<const uint32_t> index_buffer);

int main(int argc, char* argv[])
{
	namespace fs = std::filesystem;

	if (argc < 2)
	{
		std::cerr << "bad number of args: expected executable src"
			<< "\nsrc is a csv-like file with two columns (x and y coordinate), one point per line. Expected separator: SPACE"
			<< std::endl;
		return 1;
	}

	fs::path src_path = argv[1];
	std::error_code ec;
	if (!fs::is_regular_file(src_path, ec))
	{
		std::cerr << "bad source path: " << argv[1] << std::endl;
		return 1;
	}
	fs::path dir = src_path.parent_path();

	Timer timer;
	std::vector<bwd::Vec2> points;
	{
		// load points
		std::fstream file{ argv[1], std::ios_base::in };
		if (!file.is_open())
		{
			std::cerr << "could not open " << argv[1] << std::endl;
			return 1;
		}
		bwd::Vec2 p;
		while (file >> p.x >> p.y)
		{
			points.push_back(p);
		}
		timer.mark("read input");
	}
	

	std::vector<uint32_t> index_buffer;
	bwd::BowyerWatsonMesher2D mesher;
	mesher.triangulate(points, index_buffer);
	timer.mark("triangulate");

	{
		// write output
		fs::path dst_path = dir / "dst.obj";
		std::fstream file{ dst_path, std::ios_base::out | std::ios_base::binary };
		if (!file.is_open())
		{
			std::cerr << "could not open " << dst_path.string() << std::endl;
			return 1;
		}

		if (!write_obj(file, points, index_buffer))
		{
			std::cerr << "failed to write output" << std::endl;
			return 1;
		}
		timer.mark("write output");
	}

	std::cout << timer;

	return 0;
}

bool write_obj(std::ostream& os, std::span<const bwd::Vec2> points, std::span<const uint32_t> index_buffer)
{
	if (!os)
	{
		return false;
	}
	if (points.size() > size_t(~uint32_t(0)))
	{
		// too many points
		return false;
	}

	if ((index_buffer.size() % 3) != 0)
	{
		return false;
	}

	const uint32_t n_points = static_cast<uint32_t>(points.size());
	for (uint32_t index : index_buffer)
	{
		if (index >= n_points)
		{
			// index out of bounds in the point array
			return false;
		}
	}

	
	auto write_num = []<typename T>(std::ostream& stream, T value)
	{
		constexpr std::size_t buffer_size = 32;
		char buffer[buffer_size];

		std::to_chars_result result = std::to_chars(buffer, buffer + buffer_size, value);
		assert(result.ec == std::errc{});
		stream.write(buffer, result.ptr - buffer);
	};

	os << "# vertices\n";
	for (uint32_t i = 0; i < n_points; ++i)
	{
		// v x y z [w], with optional w
		os << "v ";
		// x
		write_num(os, points[i].x);
		os.put(' ');
		// y
		write_num(os, points[i].y);
		os << " 0\n"; 
	}

	os << "# faces\n";
	for (size_t i = 0, n = index_buffer.size(); i < n; i += 3)
	{
		// obj indices start from 1
		// f idx0 idx1 idx2
		os << "f ";
		write_num(os, index_buffer[i] + 1);
		os.put(' ');
		write_num(os, index_buffer[i + 1] + 1);
		os.put(' ');
		write_num(os, index_buffer[i + 2] + 1);
		os.put('\n');
	}

	return true;
}
