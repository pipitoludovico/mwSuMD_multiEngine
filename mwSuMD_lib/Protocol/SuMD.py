import os
import shutil
from warnings import filterwarnings

import pandas as pd

from mwSuMD_lib.MDutils.SimulationChecker import Checker
from mwSuMD_lib.Parsers.InputfileParser import mwInputParser
from mwSuMD_lib.Protocol import ProtocolSelector
from mwSuMD_lib.Utilities.Loggers import Logger

filterwarnings(action='ignore')


class suMD1(mwInputParser):
    pars = mwInputParser()
    parameters, selection_list, parameterFolderPath = pars.getSettings()
    settings_df = pd.DataFrame(sorted(parameters.items()), columns=['Setting', 'Parameter'])

    def __init__(self, openMM):
        super(mwInputParser, self).__init__()
        self.openMM = openMM
        self.checker = Checker(self.openMM)
        self.ProtocolRunner = ProtocolSelector.ProtocolRunner(self.openMM)
        self.scores = None
        self.output_to_check = 0
        self.checkVals_1 = []
        self.checkVals_2 = []
        self.bestWalker = None
        self.fails = 0
        self.condition = None
        self.lastNumberCV = None
        self.cycle = len([traj for traj in os.listdir('./trajectories') if traj.endswith('.xtc')])
        if self.cycle == 0:
            Logger.LogToFile('ad', '',
                             "If you want to use a custom input file for your engine of choice, please, place it in the './system' folder, and call it \n "
                             "production.inp/namd/mdp (according to your engine). MwSuMD will use that instead of the default file. \n"
                             "If you choose to do so, make sure it points to a folder named 'restart' for continuing from the last binaries!\n")
        Logger.PrintSettingsToFile("w", self.cycle, self.settings_df)
        Logger.countTraj_logTraj(self.initialParameters, self.selection_list)
        self.run_First()

    def run_First(self):
        # purging old tmp folders to start
        if os.path.exists("./tmp"):
            print("Found existing ./tmp. Purging the folder for the first cycle.")
            shutil.rmtree('./tmp', ignore_errors=True)

        self.runProtocol()

    def UpdateCondition(self) -> None:
        """Compares the values of the cycle just run against the cutoffs. NumberCV can be edited live, so the
        values (self.metric_1/self.metric_2) always come from the cycle that ran with the current NumberCV."""
        def reached(value, idx):
            if self.parameters[f'Transition_{idx}'] == 'positive':
                return value > self.parameters[f'Cutoff_{idx}']
            return value < self.parameters[f'Cutoff_{idx}']

        if self.parameters['NumberCV'] == 1:
            # a single CV can be given as Metric_2 alone: its cutoff and transition are then the _2 ones
            x = 2 if self.parameters['Metric_2'] and not self.parameters['Metric_1'] else 1
            self.condition = reached(self.metric_1, x)
        else:
            self.condition = reached(self.metric_1, 1) and reached(self.metric_2, 2)

    def run_mwSuMD(self):
        # a loop, not recursion: every recovered error used to stack a frame that ran its own final relaxation
        while not self.condition:
            try:
                self.compareAndUpdateSettings()
                self.runProtocol()
                self.UpdateCondition()
            except Exception as e:
                print("Conditions changed: rerunning mwSuMD")
                print(repr(e))
                os.chdir(mwInputParser.folder)
                self.selection_list.clear()
                self.parameters, self.selection_list, self.parameterFolderPath = mwInputParser().getSettings()

        Logger.LogToFile('w', self.cycle,
                         "#" * 200 + "\nTHRESHOLD METRICS REACHED: FINAL RELAXATION PROTOCOL:\n" + "#" * 200)
        if not self.openMM:
            self.checker.relaxSystemMulti()
        else:
            self.checker.relaxSystem()

    def runProtocol(self):
        mwInputParser().getRestartOutput()
        self.bestWalker, self.scores, self.output_to_check = self.ProtocolRunner.runStandardProtocol()

        if self.parameters['NumberCV'] != self.lastNumberCV:
            # the CV set changed live: values collected for the old set say nothing about the new one
            if self.lastNumberCV is not None:
                Logger.LogToFile('ad', self.cycle, f"NumberCV changed from {self.lastNumberCV} to "
                                                   f"{self.parameters['NumberCV']}: stuck-check values reset.")
            self.checkVals_1.clear()
            self.checkVals_2.clear()
            self.lastNumberCV = self.parameters['NumberCV']

        if self.initialParameters['NumberCV'] == 1:
            metrics = self.output_to_check
            self.checkVals_1.append(self.output_to_check)
        else:
            metrics = list(self.output_to_check.keys())
            self.checkVals_1.append(self.output_to_check[metrics[0]])
            self.checkVals_2.append(self.output_to_check[metrics[1]])
        self.cycle += 1

        if self.parameters['CheckEvery'] is not None:
            if self.cycle % int(self.initialParameters.get('CheckEvery')) == 0:
                if self.parameters['NumberCV'] == 1:
                    self.fails = self.checker.checkIfFailed(self.checkVals_1, None, self.fails)
                else:
                    self.fails = self.checker.checkIfFailed(self.checkVals_1, self.checkVals_2, self.fails)
                self.checkVals_1.clear()
                self.checkVals_2.clear()
        else:
            if self.cycle % int(self.parameters['RelaxTime'] * 1000 / self.parameters['Timewindow']) == 0:
                if self.parameters['NumberCV'] == 1:
                    self.fails = self.checker.checkIfFailed(self.checkVals_1, None, self.fails)
                else:
                    self.fails = self.checker.checkIfFailed(self.checkVals_1, self.checkVals_2, self.fails)
                self.checkVals_1.clear()
                self.checkVals_2.clear()

        if self.parameters['NumberCV'] == 1:
            self.metric_1, self.metric_2 = float(self.output_to_check), None
            return self.metric_1
        else:
            self.metric_1 = float(self.output_to_check[metrics[0]])
            self.metric_2 = float(self.output_to_check[metrics[1]])
            return self.metric_1, self.metric_2

    def compareAndUpdateSettings(self) -> None:
        parametersSnapshot = self.parameters.copy()
        selectionSnapshot = self.selection_list.copy()
        self.selection_list.clear()
        self.parameters, self.selection_list, self.parameterFolderPath = self.pars.getSettings()

        excluded_keys = {'ACTUAL_DISTANCE'}
        if self.parameters['MDEngine'] != 'GROMACS':
            excluded_keys.update({'coor', 'vel', 'xsc'})
        else:
            excluded_keys.update({'CPT', 'GRO', 'TPR'})

        filtered_snapshot = {k: v for k, v in parametersSnapshot.items() if k not in excluded_keys}
        filtered_current = {k: v for k, v in self.parameters.items() if k not in excluded_keys}

        settings_changed = filtered_snapshot != filtered_current
        selections_changed = set(selectionSnapshot) != set(self.selection_list)

        if settings_changed or selections_changed:
            changes = [f"{key}: {value}" for key, value in filtered_current.items()
                       if key not in filtered_snapshot or filtered_snapshot[key] != value]

            new_selections = set(self.selection_list) - set(selectionSnapshot)

            if changes or new_selections:
                try:
                    with open('walkerSummary.log', 'a') as walkCheck:
                        log_entry = f"Changed settings during protocol: {changes}"
                        if new_selections:
                            log_entry += f" | New selections: {new_selections}"
                        walkCheck.write(log_entry + "\n")
                except Exception as e:
                    Logger.LogToFile('w', self.cycle, f"Error logging changes: {repr(e)}")

            Logger.PrintSettingsToFile("w", self.cycle, self.settings_df)

        if 'ACTUAL_DISTANCE' in parametersSnapshot:
            self.parameters['ACTUAL_DISTANCE'] = parametersSnapshot['ACTUAL_DISTANCE']
