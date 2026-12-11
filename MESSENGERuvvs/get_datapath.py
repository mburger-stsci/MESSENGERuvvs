from nexoclom2 import NexoclomConfig
from nexoclom2.utilities.exceptions import ConfigfileError


def get_datapath():
    config = NexoclomConfig()
    if hasattr(config, 'messengerdir'):
        return config.messengerdir
    else:
        raise ConfigfileError('MESSENGERuvvs.get_data_path',
                              'MESSENGERDIR not set in config file')
