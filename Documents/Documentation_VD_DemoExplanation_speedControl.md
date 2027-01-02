# Demo: speed control from rest, and back to rest

*`DemoScripts/script_demo_VD_speedControl.m` (menu: "Speed control from rest, and back to rest"); it shows `fcn_VD_dt7dofRK4` with the option `TireSlipStates`, and the speed controller `fcn_VD_controllerDriverSpeedProportionalIntegral` (W200, W202). A demo explanation (D114): what to notice, panel by panel, and the questions and choices behind the design. The tests of the tire model, with more cases: `Documentation_VDClass_Review_LowSpeedTires.md`.*

**Status:** 2027-01-01, Sean Brennan (drafted with Claude). Built after two rounds of mock-ups, the second approved (D384); the demo is approved (D385).

## How to run it
First run `script_demo_VD` from the repo root (it installs the libraries and puts the folders on the path), then choose the demo from its menu, or type:
```matlab
script_demo_VD_speedControl
```
To open it at a panel, give its number:
```matlab
demoStartPanel = 4; script_demo_VD_speedControl
```
Each animation plays once, and a still panel stays 3 seconds. To read a panel in detail, pause (space bar).

## Panel by panel
Units: speeds in m/s, times in s, distances in m, torques in N-m and yaw rates in degrees per second (deg/s), as in the figure.

### Panel 1: why the usual tire models fail near zero speed
![Left: the yaw rate after a step of steering at 20, 1 and 0.3 m/s. Right: how fast the tires react, against speed, and the limits for two time steps](../Images/DemoExplanation_speedControl_panel01.png)

Slip is a speed divided by the wheel's speed, so the tires react at a rate that grows as 1/speed. Runge-Kutta needs steps shorter than about 2.8 divided by that rate: the thin lines.

### Panel 2: the kinematic model works at low speed, and only there
![Left: yaw rate of the kinematic car and of the car with tires in steady turns. Right: how far apart they are](../Images/DemoExplanation_speedControl_panel02.png)

### Panel 3: one tire model that also works at rest
![Left: the tires no longer react faster as the car slows. Right: the yaw rate follows the kinematic one while the car speeds up from rest](../Images/DemoExplanation_speedControl_panel03.png)

### Panel 4: from rest to 25 m/s, and back to rest
![The car on its road, its speed against the target, and the torque on all wheels](../Images/DemoExplanation_speedControl_panel04.png)

Notice the torque at the end: the controller keeps the brakes on, and the tires hold the car still.

### Panel 5: speed controllers compared
![Left: a P controller stays behind, a PI controller does not. Right: a PI controller with three time constants](../Images/DemoExplanation_speedControl_panel05.png)

### Panel 6: wheels that spin on ice
![Two cars on ice; with 300 N-m the front wheels spin, with 240 N-m they grip](../Images/DemoExplanation_speedControl_panel06.png)

Notice the yellow marks on the front wheels: after 3 s one wheel has turned once, the other about 20 times, and the cars are almost side by side.

### Panel 7: main points
![Five main points with their numbers](../Images/DemoExplanation_speedControl_panel07.png)

## The idea
With slip as a state, each tire is a spring that sliding stretches and rolling relaxes. Nothing is divided by speed, so one model serves from rest to highway speed. The idea is Bernard and Clover's (SAE 950311, 1995), with changes of this library's own: the stretch stops where friction cannot hold more, and friction limits the damping near zero speed too. The equations are in the help of `fcn_VD_tireSlipStates`.

**The time step:** 10 steps in each period of the fastest natural frequency. The paper's formulas take the wheels as locked and give about 8 Hz. A wheel that can turn swings against its tire at 50 to 57 Hz, and that sets the step: 1.8 ms.

As a student would type it:
```matlab
load(fullfile('Data','vehicleParameters_2013ToyotaPriusFour.mat'), 'vehicleParameters');
parameters = fcn_VD_controllerDriverSpeedProportionalIntegral("defaults", vehicleParameters, TimeConstant=0.5);
parameters.TargetSpeed = 10;                                                                   % m/s
speedController = struct('Function', @fcn_VD_controllerDriverSpeedProportionalIntegral, 'Parameters', parameters);
states = fcn_VD_dt7dofRK4([0 0 0 0 0 0], 0.01, [0 20], [0 0 0; 20 0 0], vehicleParameters, ...
    TorqueController=speedController, TireSlipStates="defaults", FigNum=1);
```

## How the tire model was checked
With `fcn_VD_dt7dofRK4` and the 2013 Prius, without drag and rolling resistance:

| Check | By hand or reference | Result |
|---|---|---|
| Locked wheels on a 30% slope from 5 m/s, friction 0.35 | stops after 26.61 m | 26.67 m, and stays |
| The same on a 40% slope | must not stop | does not stop |
| Slide sideways down a 20% bank from 3 m/s, friction 0.35 | 3.12 m | 3.12 m, rests at 3.08 m |
| Parked on a 10% slope, then ice (friction 0.05), speed after 3 s | 1.46 m/s | 1.47 m/s |
| Front wheels spinning on ice (friction 0.1), speed after 1 s | 0.58 m/s | 0.57 m/s |
| Steady turns, 8 to 22 m/s: yaw rate | slip from the speeds | within 0.1% |
| Braking in a turn from 20 m/s, friction 0.9 and 0.4: place after 2 s | slip from the speeds | 1 cm apart with short relaxation lengths; 4 to 10 cm with the defaults, whose forces build up more slowly |
| Runs without the option | the solver before the change | the same, bit for bit (16 runs) |

**What is not verified:**
- No measured data: nothing was compared with a real car at walking pace.
- The relaxation length along the wheel (0.091 m) is the paper's guess; its authors know of no measured one. It sets the 50 to 57 Hz, and so the time step. The sideways one (0.91 m) is the paper's value for a passenger car, and may be long for a Prius tire.
- The changes to the paper are not published work that has been checked.

## Design questions and choices
1. **Why not mix a kinematic model in at low speed?** That was the first plan (D379). A kinematic car cannot slide sideways, and its wheels cannot spin. In the test on a 20% bank it stopped at once, where a car slides 3.12 m.
2. **Why a time constant of 0.5 s?** Sean's choice (D384). 0.25 s halves the error here, but this model has no delay between the torque asked for and the torque at the wheels. A real car has one, so a very quick controller would work less well there. **This is the demo's weakest point:** it cannot show how quick is too quick.
3. **Why does the target rise and fall slowly?** At 2.5 m/s each second the car can follow it. With a jump in the target, the torque limit decides the speed, not the controller.
4. **Why 240 and 300 N-m on ice?** One lies just below the grip of the front tires, 258 N-m, and one just above.
5. **Why is panel 6 slower than real time?** In real time the spinning wheel would turn more than half a turn between two pictures, and would seem to turn backward.

**Left out on purpose:** reverse driving, since a negative torque is a brake in this solver.

## Try this
- Set `timeConstant = 1;`: how far does the car fall behind in panel 4?
- Set `iceFriction = 0.2;`: do the wheels still spin with 300 N-m?

A changed setting makes the demo compute its runs again, about half a minute, and rewrites `Data/demoData_speedControl.mat`. Set it back afterward.

## Where it is tested
The tire model: `script_test_fcn_VD_tireSlipStates`, and `script_test_fcn_VD_brushVehicleRK4`, TEST cases 20004 to 20012. The demo's numbers: `script_test_fcn_VD_demoRunExample`, TEST case 20037.

## Tests for the user
(none)

## Open questions
(none)

## Change log
- 2027-01-01, Claude (W189): the form of demo script v2.2. Each panel's text starts with its number, every number has a unit, and the axes' units are in square brackets. The pictures are redrawn; no result has changed.
- 2027-01-01 7:58 PM, Sean: "A: Approve the demo". **T043** (does the demo play well, and are its points clear?) is closed (D385)
- 2027-01-01, Claude: built (W200, D384), from the second mock-up (`Documentation_VDClass_Review_SpeedControlDemo.md`). New since then: the car on its road in panel 4, the two cars with marks on their wheels in panel 6, and one color for each thing through all panels.
