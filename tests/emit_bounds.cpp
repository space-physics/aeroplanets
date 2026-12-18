#include <emit/emit.hpp>
#include <cstdlib>
#include <iostream>

class TestEmit : public Emit
{
public:
	TestEmit() : Emit(ublas::vector<double>(), 0, "O", "") {}

	void ComputeReaction(boost::shared_ptr<Chem>, boost::shared_ptr<GeoObs>, bool,
		std::map<std::string, std::map<double, double> >, std::string,
		std::string, std::string) override {}
	std::string Info() override { return ""; }

protected:
	void WriteExtraInfo() override {}
};

static void check(bool condition, const char* message)
{
	if(!condition)
	{
		std::cerr << message << std::endl;
		std::exit(EXIT_FAILURE);
	}
}

static void checkOutOfRange(TestEmit& emit, int index)
{
	bool verThrows = false;
	bool limbThrows = false;
	try { emit.GetVER(index); } catch(const Error&) { verThrows = true; }
	try { emit.GetLimb(index); } catch(const Error&) { limbThrows = true; }
	check(verThrows && limbThrows, "Out-of-range emission index was accepted");
}

int main()
{
	TestEmit emit;
	checkOutOfRange(emit, 0);

	emit.mColEmitphcm_3s_1.resize(1);
	emit.mColEmitphcm_3s_1[0] = 3;
	emit.mProfileIntegratedR.resize(1);
	emit.mProfileIntegratedR[0] = 4;
	check(emit.GetVER(-1)[0] == 3, "Negative VER index must return total emission");
	check(emit.GetLimb(-1)[0] == 4, "Negative limb index must return total profile");

	for(int i = 0; i < 2; ++i)
	{
		const double wavelength = 100.0 + i;
		emit.mLambdanm.push_back(wavelength);
		emit.mEmitSpectrumcm_3s_1[wavelength].resize(1);
		emit.mEmitSpectrumcm_3s_1[wavelength][0] = 10 + i;
		emit.mProfileSpR[wavelength].resize(1);
		emit.mProfileSpR[wavelength][0] = 20 + i;
	}
	for(int i = 0; i < 2; ++i)
	{
		check(emit.GetVER(i)[0] == 10 + i, "Valid VER index returned the wrong emission");
		check(emit.GetLimb(i)[0] == 20 + i, "Valid limb index returned the wrong profile");
	}
	checkOutOfRange(emit, 2);
	checkOutOfRange(emit, 3);
}
